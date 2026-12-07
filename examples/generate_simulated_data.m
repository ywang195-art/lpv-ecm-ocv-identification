function generate_simulated_data(sim_dir)
% GENERATE_SIMULATED_DATA  Generate the simulated datasets of four
% chemistries (LFP, LMO, NMC, NCA).
%
%   generate_simulated_data(sim_dir)
%
% The 1RC ECM is simulated with the zero-order-hold discretization. The
% parameter lookup tables R0, R1, C1 and the OCV-SOC curves are taken from
% Tran et al. (2021), Batteries 7(3), 51 (tables 6-9 and figure 6,
% digitized), and stored in ECM_params_4chemistries.mat. The currents are
% the CALCE NMC DST, FUDS, US06 and BJDST profiles at 25 degC
% (<PROFILE>_current.mat). The DST current is scaled to +1C/-2C of the
% nominal capacity and the other profiles with the same scaling; the SOC
% starts at 90%. The validation profiles are cut where the SOC leaves the
% range covered by the DST profile.
% Output: <sim_dir>/sim_data_<chem>.mat (DST) and sim_data_<chem>_<PROFILE>.mat

if nargin < 1, sim_dir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'data', 'simulation'); end

params   = load(fullfile(sim_dir, 'ECM_params_4chemistries.mat'));
profiles = {'DST', 'FUDS', 'US06', 'BJDST'};
cur = struct();
for p = 1:numel(profiles)
    s = load(fullfile(sim_dir, [profiles{p} '_current.mat']));
    cur.(profiles{p}) = s.ib(:);
end
imin = min(cur.DST);
imax = max(cur.DST);
dt = 1;
z0 = 0.9;

for chem = {'LFP', 'LMO', 'NMC', 'NCA'}
    c   = chem{1};
    Cap = params.(['CAP_' c '_mAh'])/1000;          % nominal capacity (Ah)

    SOC_table     = params.SOC_table;
    R0_table      = params.(['R0_' c]);
    R1_table      = params.(['R1_' c]);
    TAU1_table    = R1_table.*params.(['C1_' c]);
    SOC_OCV_table = params.(['SOC_OCV_' c]);

    for p = 1:numel(profiles)
        % current scaled so that the DST profile spans [-2C, +1C]
        ib = -2*Cap + 3*Cap*(cur.(profiles{p}) - imin)/(imax - imin);
        z  = z0 + cumsum(ib)*dt/(Cap*3600);
        if p == 1
            z_min = min(z);
        else
            n  = find(z < z_min, 1) - 1;              % stay within the DST SOC range
            if ~isempty(n), ib = ib(1:n); z = z(1:n); end
        end
        t = (0:numel(ib)-1)'*dt;

        R0   = interp1(SOC_table, R0_table, z, 'pchip', 'extrap');
        R1   = interp1(SOC_table, R1_table, z, 'pchip', 'extrap');
        TAU1 = interp1(SOC_table, TAU1_table, z, 'pchip', 'extrap');
        OCV  = interp1(SOC_OCV_table(:,1), SOC_OCV_table(:,2), z, 'pchip', 'extrap');

        % ZOH simulation of the 1RC ECM
        N  = numel(ib);
        vb = zeros(N, 1);
        v1 = 0;
        for k = 1:N
            vb(k) = v1 + R0(k)*ib(k) + OCV(k);
            v1 = exp(-dt/TAU1(k))*v1 + R1(k)*(1 - exp(-dt/TAU1(k)))*ib(k);
        end

        if p == 1, f = ['sim_data_' c '.mat']; else, f = ['sim_data_' c '_' profiles{p} '.mat']; end
        save(fullfile(sim_dir, f), 'ib', 'vb', 't', 'z', ...
            'R0', 'R1', 'TAU1', 'OCV', 'R0_table', 'R1_table', 'TAU1_table', 'SOC_table', 'SOC_OCV_table');
        fprintf('%s %-5s: N = %5d, SOC %.3f -> %.3f\n', c, profiles{p}, N, max(z), min(z));
    end
end
end

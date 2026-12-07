function generate_simulated_data(sim_dir)
% GENERATE_SIMULATED_DATA  Generate the simulated datasets of four
% chemistries (LFP, LMO, NMC, NCA).
%
%   generate_simulated_data(sim_dir)
%
% The 1RC ECM is simulated with the zero-order-hold discretization. The
% parameter lookup tables R0, R1, C1 and the OCV-SOC curves are taken from
% Tran et al. (2021), Batteries 7(3), 51 (tables 6-9 and figure 6,
% digitized), and stored in ECM_params_4chemistries.mat. The current is the
% CALCE NMC DST profile at 25 degC (DST_current.mat), scaled to +1C/-2C of
% the nominal capacity; the SOC starts at 90%.
% Output: <sim_dir>/sim_data_<chem>.mat

if nargin < 1, sim_dir = fullfile(fileparts(fileparts(mfilename('fullpath'))), 'data', 'simulation'); end

params = load(fullfile(sim_dir, 'ECM_params_4chemistries.mat'));
dst    = load(fullfile(sim_dir, 'DST_current.mat'));
dt = 1;
z0 = 0.9;

for chem = {'LFP', 'LMO', 'NMC', 'NCA'}
    c   = chem{1};
    Cap = params.(['CAP_' c '_mAh'])/1000;          % nominal capacity (Ah)

    % current scaled to [-2C, +1C]
    i0 = dst.ib;
    ib = -2*Cap + 3*Cap*(i0 - min(i0))/(max(i0) - min(i0));
    t  = (0:numel(ib)-1)'*dt;
    z  = z0 + cumsum(ib)*dt/(Cap*3600);

    SOC_table     = params.SOC_table;
    R0_table      = params.(['R0_' c]);
    R1_table      = params.(['R1_' c]);
    TAU1_table    = R1_table.*params.(['C1_' c]);
    SOC_OCV_table = params.(['SOC_OCV_' c]);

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

    save(fullfile(sim_dir, ['sim_data_' c '.mat']), 'ib', 'vb', 't', 'z', ...
        'R0', 'R1', 'TAU1', 'OCV', 'R0_table', 'R1_table', 'TAU1_table', 'SOC_table', 'SOC_OCV_table');
    fprintf('%s: N = %d, SOC %.3f -> %.3f\n', c, N, max(z), min(z));
end
end

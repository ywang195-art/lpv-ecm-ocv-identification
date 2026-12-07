function d = load_dataset(dataset, condition, profile, data_root)
% LOAD_DATASET  Load one profile of a dataset with the SOC and the
% identification settings used in the paper.
%
%   d = load_dataset(dataset, condition, profile, data_root)
%
%   dataset    'SIM'  simulated batteries   condition: 'LFP', 'LMO', 'NMC', 'NCA'
%              'NMC'  CALCE NMC             condition: 0, 25, 45 (degC)
%              'LFP'  CALCE LFP             condition: 0, 10, 20, 25, 30, 40, 50 (degC)
%   profile    'DST' (identification) or a validation profile in d.valid_profiles
%   data_root  folder holding simulation/ and CALCE/
%
% Fields of d
%   t, ib, vb, z, dt          time (s), current (A), voltage (V), SOC (-), sampling period (s)
%   knot_span, lambda         identification settings
%   valid_profiles            profiles used for validation
%   ocv_ref                   [SOC OCV] of the OCV test (CALCE data)
%   truth                     true R0, R1, TAU1, OCV at z (simulated data)
%
% SOC is computed by Coulomb counting. The capacity is set so that each
% profile ends at 0% SOC at the lower cut-off voltage; the profiles start at
% 80% SOC (NMC) or 100% SOC (LFP). The simulated data carry their true SOC.

d = struct('ocv_ref', [], 'truth', []);

switch upper(dataset)
    case 'SIM'
        chems = {'LFP', 'LMO', 'NMC', 'NCA'};
        q = find(strcmpi(chems, condition));
        if strcmpi(profile, 'DST'), name = chems{q}; else, name = [chems{q} '_' upper(profile)]; end
        f = fullfile(data_root, 'simulation', ['sim_data_' name '.mat']);
        if ~isfile(f), generate_simulated_data(fullfile(data_root, 'simulation')); end
        s = load_file(f);
        d.t = s.t(:); d.ib = s.ib(:); d.vb = s.vb(:); d.z = s.z(:);
        d.truth = struct('R0', s.R0(:), 'R1', s.R1(:), 'TAU1', s.TAU1(:), 'OCV', s.OCV(:));
        ks = [25 20 20 25];
        d.knot_span = ks(q);
        d.lambda = 1e-7;
        d.valid_profiles = {'FUDS', 'US06', 'BJDST'};

    case 'NMC'
        cfg = [0 30 1e-8; 25 90 1e-9; 45 80 1e-8];     % temperature, knot span, lambda
        r = cfg(:,1) == condition;
        s = load_file(fullfile(data_root, 'CALCE', sprintf('NMC_%s_%d_80.mat', upper(profile), condition)));
        d.t = s.t(:); d.ib = s.ib(:); d.vb = s.vb(:);
        d.z = coulomb_count(d.ib, d.t, 0.8);
        d.ocv_ref = [s.SOC(:) s.OCV(:)];
        d.knot_span = cfg(r,2);
        d.lambda = cfg(r,3);
        d.valid_profiles = {'FUDS', 'US06', 'BJDST'};

    case 'LFP'
        s = load_file(fullfile(data_root, 'CALCE', sprintf('LFP_%s_%dC.mat', upper(profile), condition)));
        o = load_file(fullfile(data_root, 'CALCE', sprintf('LFP_OCV_%dC.mat', condition)));
        d.t = s.t(:); d.ib = s.I(:); d.vb = s.V(:);
        d.z = coulomb_count(d.ib, d.t, 1);
        d.ocv_ref = [o.SOC(:) o.OCV_dc(:)];             % C/20 discharge
        d.knot_span = 20;
        d.lambda = 1e-8;
        d.valid_profiles = {'FUDS', 'US06'};

    otherwise
        error('Unknown dataset %s', dataset);
end
d.dt = d.t(2) - d.t(1);
end


function z = coulomb_count(ib, t, z0)
% SOC from z0 down to 0 at the end of the profile
dt  = t(2) - t(1);
Cap = -sum(ib)*dt/z0;
z   = z0 + cumsum(ib)*dt/Cap;
end


function s = load_file(f)
if ~isfile(f)
    error(['Data file not found: %s\nThe datasets are not distributed with this repository; ' ...
        'see the Data section of README.md.'], f);
end
s = load(f);
end

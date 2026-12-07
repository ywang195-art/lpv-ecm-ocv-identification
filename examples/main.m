%% Joint identification of ECM parameters and OCV with the LPV framework
% Select a dataset and a condition; the identification on the DST profile
% and the validation on the other profiles are the same for every dataset.
%
%   dataset = 'SIM'  condition = 'LFP' | 'LMO' | 'NMC' | 'NCA'
%                    (simulated batteries, no download needed)
%   dataset = 'NMC'  condition = 0 | 25 | 45                    (degC)
%   dataset = 'LFP'  condition = 0 | 10 | 20 | 25 | 30 | 40 | 50 (degC)
%                    (CALCE data, see the Data section of README.md)

dataset   = 'SIM';
condition = 'NMC';

repo = fileparts(fileparts(mfilename('fullpath')));
addpath(fullfile(repo, 'src'));
if ~exist('data_root', 'var'), data_root = fullfile(repo, 'data'); end
mape_ = @(x, x_ref) mean(abs((x - x_ref)./x_ref))*100;

%% Identification on the DST profile
d = load_dataset(dataset, condition, 'DST', data_root);
[r0, r1, tau1, ocv, vb_fit, c_a1, c_b0, c_b1, c_oc, knots] = ...
    lpv_identify(d.ib, d.vb, d.z, d.dt, d.knot_span, d.lambda*ones(4,1));

fprintf('%s %s | knot span %d, lambda %g\n', dataset, num2str(condition), d.knot_span, d.lambda);
fprintf('DST   fit RMSE %8.4f mV | VAF %.3f%%\n', rms(d.vb(2:end) - vb_fit)*1e3, vaf(d.vb(2:end), vb_fit));

if ~isempty(d.truth)        % simulated data: compare with the true parameters
    fprintf('MAPE R0 %.3f%% | R1 %.3f%% | tau1 %.3f%% | OCV %.4f%%\n', mape_(r0, d.truth.R0), ...
        mape_(r1, d.truth.R1), mape_(tau1, d.truth.TAU1), mape_(ocv, d.truth.OCV));
end
if ~isempty(d.ocv_ref)      % measured data: compare the OCV with the OCV test
    [zu, iu] = unique(d.z);
    grid = linspace(min(d.z), max(d.z), 100);
    ocv_meas = interp1(d.ocv_ref(:,1), d.ocv_ref(:,2), grid, 'linear', 'extrap');
    ocv_grid = interp1(zu, ocv(iu), grid);
    fprintf('OCV vs. OCV test | RMSE %.2f mV | MAPE %.3f%%\n', rms(ocv_grid - ocv_meas)*1e3, mape_(ocv_grid, ocv_meas));
end

figure('Name', 'Identified parameters');
tiledlayout(2, 2, 'TileSpacing', 'compact');
est = {r0, r1, tau1, ocv};
lab = {'R_0 (\Omega)', 'R_1 (\Omega)', '\tau_1 (s)', 'OCV (V)'};
ref = {};
if ~isempty(d.truth), ref = {d.truth.R0, d.truth.R1, d.truth.TAU1, d.truth.OCV}; end
for p = 1:4
    nexttile; plot(d.z*100, est{p}, 'LineWidth', 1.5); hold on
    if ~isempty(ref), plot(d.z*100, ref{p}, '--', 'LineWidth', 1.5); end
    if p == 4 && ~isempty(d.ocv_ref), plot(d.ocv_ref(:,1)*100, d.ocv_ref(:,2), '--', 'LineWidth', 1.5); end
    ylabel(lab{p}, 'Interpreter', 'tex'); xlabel('SOC (%)', 'Interpreter', 'tex'); xlim([min(d.z) max(d.z)]*100);
end
if ~isempty(ref), legend('Identified', 'True', 'Location', 'best', 'Interpreter', 'tex');
else, legend('Identified', 'OCV test', 'Location', 'best', 'Interpreter', 'tex'); end

figure('Name', 'Terminal voltage');
tiledlayout(numel(d.valid_profiles) + 1, 1, 'TileSpacing', 'compact');
nexttile; plot(d.t(2:end), d.vb(2:end), d.t(2:end), vb_fit, '--', 'LineWidth', 1.5);
title('DST: fitting', 'Interpreter', 'tex'); ylabel('Voltage (V)', 'Interpreter', 'tex');
legend('Data', 'Model', 'Location', 'best', 'Interpreter', 'tex');

%% Validation: free-run simulation on unseen profiles
for p = 1:numel(d.valid_profiles)
    v = load_dataset(dataset, condition, d.valid_profiles{p}, data_root);
    vb_sim = lpv_simulate(v.ib, v.z, c_a1, c_b0, c_b1, c_oc, knots);
    fprintf('%-5s sim RMSE %8.4f mV | VAF %.2f%%\n', d.valid_profiles{p}, rms(v.vb - vb_sim)*1e3, vaf(v.vb, vb_sim));

    nexttile; plot(v.t, v.vb, v.t, vb_sim, '--', 'LineWidth', 1.5);
    title([d.valid_profiles{p} ': prediction'], 'Interpreter', 'tex'); ylabel('Voltage (V)', 'Interpreter', 'tex');
end
xlabel('Time (s)', 'Interpreter', 'tex');

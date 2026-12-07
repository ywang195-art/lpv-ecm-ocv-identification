function prepare_calce_lfp(dynamic_dir, ocv_dir, out_dir)
% PREPARE_CALCE_LFP  Convert the CALCE A123 LFP raw Excel files (cell
% A1-007) into the MAT files used by example3_calce_lfp.m.
%
%   prepare_calce_lfp(dynamic_dir, ocv_dir)
%   prepare_calce_lfp(dynamic_dir, ocv_dir, out_dir)
%
%   dynamic_dir  folder holding the unzipped DST-US06-FUDS-<T> folders
%   ocv_dir      folder holding the unzipped OCV<T>-<date> folders
%   out_dir      output folder (default: data/CALCE next to this file)
%
% Output files
%   LFP_<PROFILE>_<T>.mat  with t, I, V for PROFILE = DST, US06, FUDS
%   LFP_OCV_<T>.mat        with t, I, V (full test) and SOC, OCV_dc, OCV_ch,
%                          OCV_avg on a common SOC grid
% for T = 0C, 10C, 20C, 25C, 30C, 40C, 50C.

if nargin < 3, out_dir = fullfile(fileparts(mfilename('fullpath')), 'CALCE'); end
if ~exist(out_dir, 'dir'), mkdir(out_dir); end

%% Dynamic profiles
dyn = {
    'DST-US06-FUDS-0',   'A1-007-DST-US06-FUDS-0-20120813.xlsx',   '0C'
    'DST-US06-FUDS-10',  'A1-007-DST-US06-FUDS-10-20120815.xlsx',  '10C'
    'DST-US06-FUDS-20',  'A1-007-DST-US06-FUDS-20-20120817.xlsx',  '20C'
    'DST-US06-FUDS-25',  'A1-007-DST-US06-FUDS-25-20120827.xlsx',  '25C'
    'DST-US06-FUDS-30',  'A1-007-DST-US06-FUDS-30-20120820.xlsx',  '30C'
    'DST-US06-FUDS-40',  'A1-007-DST-US06-FUDS-40-20120822.xlsx',  '40C'
    'DST-US06-FUDS-50',  'A1-007-DST-US06-FUDS-50-20120824.xlsx',  '50C'
};
% Step_Index of each profile in the test schedule
steps = struct('idx', {8, 16, 24}, 'name', {'DST', 'US06', 'FUDS'});

for e = 1:size(dyn, 1)
    f = fullfile(dynamic_dir, dyn{e,1}, dyn{e,2});
    T = readtable(f, 'Sheet', 'Channel_1-006', 'VariableNamingRule', 'preserve');
    for k = 1:numel(steps)
        rows = T.Step_Index == steps(k).idx;
        t = T.("Test_Time(s)")(rows); t = t - t(1);
        I = T.("Current(A)")(rows);
        V = T.("Voltage(V)")(rows);
        save(fullfile(out_dir, ['LFP_' steps(k).name '_' dyn{e,3} '.mat']), 't', 'I', 'V');
    end
    fprintf('%s done\n', dyn{e,2});
end

%% Low-current OCV tests
ocv = {
    'OCV0-20120618',   'A1-007-OCV0-20120618.xlsx',   '0C'
    'OCV10-20120611',  'A1-007-OCV10-20120611.xlsx',  '10C'
    'OCV20-20120614',  'A1-007-OCV20-20120614.xlsx',  '20C'
    'OCV25-20120905',  'A1-007-OCV-25-20120905.xlsx', '25C'
    'OCV30-20120625',  'A1-007-OCV30-20120625.xlsx',  '30C'
    'OCV40-20120627',  'A1-007-OCV40-20120627.xlsx',  '40C'
    'OCV50-20120702',  'A1-007-OCV50-20120702.xlsx',  '50C'
};
SOC = linspace(0, 1, 1001)';

for e = 1:size(ocv, 1)
    f = fullfile(ocv_dir, ocv{e,1}, ocv{e,2});
    sheets = sheetnames(f);
    sheet  = sheets(startsWith(sheets, "Channel_1"));
    T = readtable(f, 'Sheet', sheet(1), 'VariableNamingRule', 'preserve');

    t = T.("Test_Time(s)") - T.("Test_Time(s)")(1);
    I = T.("Current(A)");
    V = T.("Voltage(V)");

    [soc_dc, v_dc] = leg_to_soc(T, 5);     % C/20 discharge
    [soc_ch, v_ch] = leg_to_soc(T, 7);     % C/20 charge
    OCV_dc  = interp1(soc_dc, v_dc, SOC, 'linear');
    OCV_ch  = interp1(soc_ch, v_ch, SOC, 'linear');
    OCV_avg = (OCV_dc + OCV_ch)/2;

    save(fullfile(out_dir, ['LFP_OCV_' ocv{e,3} '.mat']), 't', 'I', 'V', 'SOC', 'OCV_ch', 'OCV_dc', 'OCV_avg');
    fprintf('%s done\n', ocv{e,2});
end
end


function [soc, v] = leg_to_soc(T, stepIdx)
% SOC of one leg of the OCV test by Coulomb counting, normalized to the
% charge passed in that leg (discharge: 1 -> 0, charge: 0 -> 1).
rows = T.Step_Index == stepIdx;
t = T.("Test_Time(s)")(rows);
I = T.("Current(A)")(rows);
v = T.("Voltage(V)")(rows);

dt = diff(t);
dt(dt < 0) = 0;                       % occasional backward time stamps
Q  = [0; cumsum(dt.*I(1:end-1))];
if stepIdx == 5
    soc = 1 + Q/abs(Q(end));
else
    soc = Q/Q(end);
end

[soc, order] = sort(soc);
v = v(order);
[soc, ia] = unique(soc, 'first');
v = v(ia);
end

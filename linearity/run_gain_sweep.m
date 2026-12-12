%% run_gain_sweep.m
% Steady-state gain for each single-input step, measured one step at a time.
%
% Both infusions start at u0 = 5 ug/kg/min and equilibrate until tStep = 50 min.
% At tStep one input steps by delta, in 0.2 increments, staying inside the
% allowed ranges (dopamine 0-7, nitroprusside 0-10). The other input stays at 5.
% Every run starts from the same equilibrium.
%
% Noise: the Patient outputs contain measurement noise. A zero-step run and
% every step run should use the same noise sequence, because Simulink restarts
% the noise generator at each run. Subtracting the zero-step run then cancels
% the noise. The script checks this: before the step, every step run must
% match the zero-step run exactly. If it does not, the subtraction is not valid
% and the script warns. Subtraction also needs every run on the same time grid,
% so the To Workspace blocks log at a fixed sample time.
%
% Outputs (in data/ and figures/, next to this file):
%   gain_results.csv      one row per step: steady-state changes and gains
%   gain_timeseries.csv   every sample of every run, raw and noise-subtracted
%   gain_vs_step.pdf      gain against step size for the four input-output pairs
%
% Needs MATLAB with Simulink. drug.slx and Patient.slxp must be next to this
% script or in a RESOURCES folder (the same search as run_linearity_test.m).

%% ---- design ----
u0       = 5;              % starting infusion for both drugs (ug/kg/min)
tStep    = 50;             % min: equilibration ends and the step happens
tEnd     = 110;            % min: 60 min after the step
dU       = 0.2;            % step increment (ug/kg/min)
dpmRange = [0 7];          % allowed dopamine range
snpRange = [0 10];         % allowed nitroprusside range
tSS      = 10;             % steady-state window at the end of each run (min)
tSample  = 0.04;           % logging sample time and maximum solver step (min)
tol      = 1e-9;

% Expected steady-state gains from the FOPTD table (transfer_fxn_table.tex).
Kexp.DPM_MAP = 3;   Kexp.DPM_CO = 5;
Kexp.SNP_MAP = -6;  Kexp.SNP_CO = 12;

%% ---- step list: multiples of dU, excluding zero ----
kD = round((dpmRange(1) - u0) / dU) : round((dpmRange(2) - u0) / dU);
kS = round((snpRange(1) - u0) / dU) : round((snpRange(2) - u0) / dU);
dpmSteps = kD(kD ~= 0) * dU;
snpSteps = kS(kS ~= 0) * dU;
fprintf('%d dopamine steps and %d nitroprusside steps (%d runs in total).\n', ...
        numel(dpmSteps), numel(snpSteps), numel(dpmSteps) + numel(snpSteps));

%% ---- paths ----
here    = fileparts(mfilename('fullpath'));
rootDir = fileparts(here);
dataDir = fullfile(here, 'data');       % CSV results
figDir  = fullfile(here, 'figures');    % PDF figures
if ~exist(dataDir, 'dir'), mkdir(dataDir); end
if ~exist(figDir, 'dir'), mkdir(figDir); end
srcDir  = '';
candidates = {here, fullfile(here, 'RESOURCES'), fullfile(rootDir, 'RESOURCES')};
for c = 1:numel(candidates)
    if exist(fullfile(candidates{c}, 'drug.slx'), 'file')
        srcDir = candidates{c};
        break;
    end
end
if isempty(srcDir)
    error('run_gain_sweep:noModel', ...
          'drug.slx not found next to %s, in its RESOURCES subfolder, or in RESOURCES one level up.', here);
end
srcMdl  = fullfile(srcDir, 'drug.slx');
mdlName = 'drug_gain';
mdlFile = fullfile(srcDir, [mdlName '.slx']);
addpath(srcDir);

%% ---- build the test model from a fresh copy of drug.slx ----
if bdIsLoaded(mdlName)
    close_system(mdlName, 0);
end
copyfile(srcMdl, mdlFile, 'f');
load_system(mdlFile);

% The two Step blocks already exist in drug.slx; each run sets their Time, Before and After.
steps  = find_system(mdlName, 'SearchDepth', 1, 'BlockType', 'Step');
blkDPM = '';
blkSNP = '';
for i = 1:numel(steps)
    nm = get_param(steps{i}, 'Name');
    if contains(nm, 'Dopamine')
        blkDPM = steps{i};
    else
        blkSNP = steps{i};
    end
end
if isempty(blkDPM) || isempty(blkSNP)
    error('run_gain_sweep:steps', 'Could not find both Step blocks in %s.', mdlName);
end

% Log every To Workspace block at a fixed sample time, so all runs share one time grid.
toWS = find_system(mdlName, 'SearchDepth', 1, 'BlockType', 'ToWorkspace');
for i = 1:numel(toWS)
    set_param(toWS{i}, 'MaxDataPoints', 'inf', 'SampleTime', num2str(tSample));
end

% Variable-step, as in drug.slx, because the Patient model is variable-step.
set_param(mdlName, 'SolverType', 'Variable-step', 'Solver', 'ode45', ...
          'RelTol', '1e-6', 'AbsTol', '1e-8', 'MaxStep', num2str(tSample), ...
          'StopTime', num2str(tEnd));
save_system(mdlName);

%% ---- baseline: zero step, equilibrium at 5 / 5 ----
setStep(blkDPM, tStep, u0, 0);
setStep(blkSNP, tStep, u0, 0);
[tB, mapB, coB] = runSim(mdlName);

% Equilibrium check: the last 5 min before the step should be flat.
win1 = tB >= 40 - tol & tB < 45 - tol;
win2 = tB >= 45 - tol & tB < tStep - tol;
fprintf('Equilibrium check (min 45-50 minus min 40-45): MAP %+.3f mmHg, CO %+.3f ml/min/kg\n', ...
        mean(mapB(win2)) - mean(mapB(win1)), mean(coB(win2)) - mean(coB(win1)));

%% ---- single-input steps ----
nDPM   = numel(dpmSteps);
nTests = nDPM + numel(snpSteps);
testInput = [repmat({'DPM'}, nDPM, 1); repmat({'SNP'}, numel(snpSteps), 1)];
testDelta = [dpmSteps(:); snpSteps(:)];

gainMAP  = nan(nTests, 1);
gainCO   = nan(nTests, 1);
ssMAP    = nan(nTests, 1);
ssCO     = nan(nTests, 1);
maxPre   = zeros(nTests, 1);
tsCells  = cell(nTests + 1, 1);
nBase    = numel(tB);
tsCells{1} = table(zeros(nBase, 1), repmat({'base'}, nBase, 1), zeros(nBase, 1), ...
                   tB, mapB, coB, zeros(nBase, 1), zeros(nBase, 1), ...
                   'VariableNames', tsNames());

for n = 1:nTests
    if strcmp(testInput{n}, 'DPM')
        setStep(blkDPM, tStep, u0, testDelta(n));
        setStep(blkSNP, tStep, u0, 0);
    else
        setStep(blkDPM, tStep, u0, 0);
        setStep(blkSNP, tStep, u0, testDelta(n));
    end
    [t, mapY, coY] = runSim(mdlName);

    if numel(t) ~= numel(tB) || max(abs(t - tB)) > tol
        error('run_gain_sweep:grid', ...
              'Run %d (%s, delta %g) is on a different time grid from the baseline. Subtraction is not valid.', ...
              n, testInput{n}, testDelta(n));
    end

    % Before the step the input is the same as the baseline, so the runs must match exactly.
    pre = t < tStep - tol;
    maxPre(n) = max([max(abs(mapY(pre) - mapB(pre))), max(abs(coY(pre) - coB(pre)))]);

    % Noise-free response: subtract the zero-step run.
    dMAP = mapY - mapB;
    dCO  = coY - coB;
    ss   = t >= tEnd - tSS - tol;
    ssMAP(n) = mean(dMAP(ss));
    ssCO(n)  = mean(dCO(ss));
    gainMAP(n) = ssMAP(n) / testDelta(n);
    gainCO(n)  = ssCO(n)  / testDelta(n);

    nS = numel(t);
    tsCells{n + 1} = table(repmat(n, nS, 1), repmat(testInput(n), nS, 1), repmat(testDelta(n), nS, 1), ...
                           t, mapY, coY, dMAP, dCO, 'VariableNames', tsNames());
end

%% ---- checks ----
fprintf('\nLargest difference from the baseline before the step: %.3g\n', max(maxPre));
if max(maxPre) > 1e-9
    warning('run_gain_sweep:noise', ...
            ['Step runs differ from the baseline before the step, so the noise is not reproduced. ' ...
             'Subtraction is NOT valid. Check the pre_step_max_diff column in gain_results.csv.']);
end

%% ---- results ----
isDPM = strcmp(testInput, 'DPM');
expMAP = nan(nTests, 1);
expCO  = nan(nTests, 1);
expMAP(isDPM)  = Kexp.DPM_MAP;   expMAP(~isDPM) = Kexp.SNP_MAP;
expCO(isDPM)   = Kexp.DPM_CO;    expCO(~isDPM)  = Kexp.SNP_CO;

res = table(testInput, testDelta, ssMAP, ssCO, gainMAP, gainCO, expMAP, expCO, maxPre, ...
            'VariableNames', {'input', 'delta_ugkgmin', 'MAP_ss_change', 'CO_ss_change', ...
                              'gain_MAP', 'gain_CO', 'table_gain_MAP', 'table_gain_CO', ...
                              'pre_step_max_diff'});
writetable(res, fullfile(dataDir, 'gain_results.csv'));
writetable(vertcat(tsCells{:}), fullfile(dataDir, 'gain_timeseries.csv'));

%% ---- summary and plot ----
titles    = {'Dopamine -> MAP', 'Dopamine -> CO', 'Nitroprusside -> MAP', 'Nitroprusside -> CO'};
inputs    = {'DPM', 'DPM', 'SNP', 'SNP'};
gainsAll  = {gainMAP, gainCO, gainMAP, gainCO};
tableGain = [Kexp.DPM_MAP, Kexp.DPM_CO, Kexp.SNP_MAP, Kexp.SNP_CO];

fprintf('\nGain summary (table value in brackets)\n');
fig = figure('Position', [100 100 900 620]);
for p = 1:4
    m = strcmp(testInput, inputs{p});
    g = gainsAll{p}(m);
    fprintf('  %-22s mean %7.3f   range %7.3f to %7.3f   [%g]\n', ...
            titles{p}, mean(g), min(g), max(g), tableGain(p));

    subplot(2, 2, p);
    plot(testDelta(m), g, 'o-'); hold on;
    yline(tableGain(p), 'k--');
    hold off;
    grid on;
    xlabel('step size \Delta u (\mug/kg/min)');
    ylabel('steady-state gain');
    title(titles{p});
end
exportgraphics(fig, fullfile(figDir, 'gain_vs_step.pdf'), 'ContentType', 'vector');

fprintf('\nSaved gain_results.csv and gain_timeseries.csv to %s, gain_vs_step.pdf to %s\n', dataDir, figDir);

%% ======================= local functions =======================

function setStep(blk, tStep, u0, delta)
% Set one Step block: change from u0 to u0 + delta at tStep.
set_param(blk, 'Time', num2str(tStep), 'Before', num2str(u0), ...
          'After', sprintf('%.4f', u0 + delta));
end

function [t, mapY, coY] = runSim(mdlName)
% Simulate once and return the time, MAP and CO columns.
out = sim(mdlName, 'ReturnWorkspaceOutputs', 'on');
[t, mapY] = getsig(out, 'MAP');
[~, coY]  = getsig(out, 'CO');
t    = t(:);
mapY = mapY(:);
coY  = coY(:);
end

function names = tsNames()
names = {'run', 'input', 'delta_ugkgmin', 't_min', 'MAP_raw', 'CO_raw', 'MAP_sub', 'CO_sub'};
end

function [t, y] = getsig(out, name)
% Same helper as run_linearity_test.m: works for timeseries or plain arrays.
v = out.get(name);
if isa(v, 'timeseries')
    t = v.Time;
    y = squeeze(v.Data);
else
    t = out.get('t');
    if isa(t, 'timeseries')
        t = t.Time;
    end
    y = squeeze(v);
end
end

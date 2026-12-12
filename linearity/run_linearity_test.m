%% run_linearity_test.m
% Tests whether the drug -> patient model is linear over the infusion range.
%
% One Simulink run applies a staircase to both drug inputs. The levels go up
% and down, and in each block DPM changes at the start and SNP changes
% tOffset minutes later. Two checks:
%
%   1. Superposition over the whole run. The measured MAP and CO are compared
%      with a prediction built from the FOPTD fits in
%      characterization/tables/transfer_fxn_table.tex (eq. 13.4, one unit-step
%      response per input and output).
%
%   2. Steady-state linearity. At the end of each block the outputs have
%      settled. A plane (linear model) and a full quadratic are fitted to the
%      steady-state map over (DPM, SNP). If the process is linear, the
%      quadratic terms are zero.
%
% The original drug.slx is not edited. The script copies it to
% drug_linearity.slx in the same folder, replaces the two Step blocks with From
% Workspace blocks, and simulates that copy. drug.slx and Patient.slxp must be
% next to this script or in a RESOURCES folder (see the paths section).
%
% Needs MATLAB with Simulink. Run this file from anywhere; paths are relative
% to this file. Outputs: data/ (CSV and MAT) and figures/ (PDF), next to this file.

%% ---- test design (edit here) ----
dpmLevels = [0 1.5 3 5 7];      % dopamine levels (ug/kg/min); capped at 7, includes nominal 5
snpLevels = [0 2.5 5 7.5 10];   % nitroprusside levels (ug/kg/min)
tHold   = 60;                % minutes per block
tOffset = 20;                % minutes after a block starts before SNP changes
dt      = 0.04;              % maximum solver step (min), same spacing as the exports
tSS     = 10;                % steady-state averaging window at block end (min)

%% ---- paths ----
here    = fileparts(mfilename('fullpath'));
rootDir = fileparts(here);
dataDir = fullfile(here, 'data');       % CSV and MAT results
figDir  = fullfile(here, 'figures');    % PDF figures
if ~exist(dataDir, 'dir'), mkdir(dataDir); end
if ~exist(figDir, 'dir'), mkdir(figDir); end

% drug.slx can sit next to this script, in a RESOURCES folder below it, or in a
% RESOURCES folder one level up. The first match is used.
srcDir = '';
candidates = {here, fullfile(here, 'RESOURCES'), fullfile(rootDir, 'RESOURCES')};
for c = 1:numel(candidates)
    if exist(fullfile(candidates{c}, 'drug.slx'), 'file')
        srcDir = candidates{c};
        break;
    end
end
if isempty(srcDir)
    error('run_linearity_test:noModel', ...
          'drug.slx not found next to %s, in its RESOURCES subfolder, or in RESOURCES one level up.', here);
end

srcMdl  = fullfile(srcDir, 'drug.slx');
mdlName = 'drug_linearity';
mdlFile = fullfile(srcDir, [mdlName '.slx']);   % the test copy sits next to drug.slx
addpath(srcDir);                                % Patient.slxp must be on the path

%% ---- staircase: snake over the grid, so each block changes levels in turn ----
dpmSeq = [];
snpSeq = [];
for i = 1:numel(snpLevels)
    js = 1:numel(dpmLevels);
    if mod(i, 2) == 0
        js = fliplr(js);                   % DPM runs back down on alternate SNP levels
    end
    for j = js
        dpmSeq(end+1) = dpmLevels(j); %#ok<AGROW>
        snpSeq(end+1) = snpLevels(i); %#ok<AGROW>
    end
end
nBlk    = numel(dpmSeq);
snpPrev = [snpSeq(1), snpSeq(1:end-1)];   % SNP value before its change in each block
tEnd    = nBlk * tHold;

idx   = 0:round((tEnd + dt) / dt);
t_in  = idx' * dt;
k     = min(floor(t_in / tHold + 1e-9) + 1, nBlk);   % block number at each time
tIn   = t_in - (k - 1) * tHold;                      % time since block start
u_dpm = reshape(dpmSeq(k), [], 1);
u_snp = reshape(snpSeq(k), [], 1);
early = tIn < tOffset - 1e-9;                        % SNP has not changed yet in this block
u_snp(early) = reshape(snpPrev(k(early)), [], 1);

assignin('base', 'u_DPM_ws', [t_in u_dpm]);   % read by the From Workspace blocks
assignin('base', 'u_SNP_ws', [t_in u_snp]);

% Analytic change list, used by the superposition prediction.
tcD = [];  dD = [];  tcS = [];  dS = [];
for n = 2:nBlk
    tn = (n - 1) * tHold;
    if dpmSeq(n) ~= dpmSeq(n - 1)
        tcD(end+1) = tn;                           %#ok<AGROW>
        dD(end+1)  = dpmSeq(n) - dpmSeq(n - 1);   %#ok<AGROW>
    end
    if snpSeq(n) ~= snpSeq(n - 1)
        tcS(end+1) = tn + tOffset;                 %#ok<AGROW>
        dS(end+1)  = snpSeq(n) - snpSeq(n - 1);   %#ok<AGROW>
    end
end

%% ---- build the test model from a fresh copy of drug.slx ----
if bdIsLoaded(mdlName)
    close_system(mdlName, 0);
end
copyfile(srcMdl, mdlFile, 'f');   % 'f' overwrites an old copy
load_system(mdlFile);

steps = find_system(mdlName, 'SearchDepth', 1, 'BlockType', 'Step');
for i = 1:numel(steps)
    nm  = get_param(steps{i}, 'Name');
    pos = get_param(steps{i}, 'Position');
    if contains(nm, 'Dopamine')
        key  = 'DPM';
        port = 2;                  % in drug.slx the Dopamine Step drives Patient in_2
    else
        key  = 'SNP';
        port = 1;                  % the Nitroprusside Step drives Patient in_1
    end
    delete_block(steps{i});        % normally also removes the line it drove
    % If a line into this Patient input survived the delete, remove it so the
    % new source can be connected.
    pth   = get_param([mdlName '/Patient'], 'PortHandles');
    oldLn = get_param(pth.Inport(port), 'Line');
    if oldLn ~= -1
        fprintf('Removing an old line into Patient/%d\n', port);
        delete_line(oldLn);
    end
    blk = [mdlName '/u_' key];
    add_block('simulink/Sources/From Workspace', blk, 'Position', pos);
    set_param(blk, 'VariableName', ['u_' key '_ws']);
    add_line(mdlName, ['u_' key '/1'], ['Patient/' num2str(port)], 'autorouting', 'on');
end

% The To Workspace blocks log MAP, CO and t but cap them at 5000 samples.
toWS = find_system(mdlName, 'SearchDepth', 1, 'BlockType', 'ToWorkspace');
for i = 1:numel(toWS)
    set_param(toWS{i}, 'MaxDataPoints', 'inf');
end

% The Patient model is variable-step, and Simulink does not allow a fixed-step
% parent to reference it, so the parent stays variable-step (as in drug.slx).
% Tight tolerances and a maximum step keep solver error small next to the signals.
set_param(mdlName, 'SolverType', 'Variable-step', 'Solver', 'ode45', ...
          'RelTol', '1e-6', 'AbsTol', '1e-8', 'MaxStep', num2str(dt), ...
          'StopTime', num2str(tEnd));

% Noise: the Patient block has Flowmeter Noise and Transducer Noise. If its
% Model Arguments list them, set both to 0 for a noise-free run. Otherwise the
% steady-state averaging below handles the noise.
save_system(mdlName);

%% ---- simulate ----
out = sim(mdlName, 'ReturnWorkspaceOutputs', 'on');
[t, MAP] = getsig(out, 'MAP');
[~,  CO] = getsig(out, 'CO');
t   = t(:);
MAP = MAP(:);
CO  = CO(:);

%% ---- check 1: superposition over the whole run ----
% FOPTD fits from transfer_fxn_table.tex, as [alpha K tau] per unit input.
G.MAP.DPM = [2.16,  3, 2.12];
G.MAP.SNP = [1.08, -6, 0.693];
G.CO.DPM  = [2.18,  5, 5.08];
G.CO.SNP  = [1.07, 12, 0.697];

base    = [mean(MAP(t < 5)), mean(CO(t < 5))];   % baseline before any change
predMAP = base(1) + unitsum(t, tcD, dD, G.MAP.DPM) + unitsum(t, tcS, dS, G.MAP.SNP);
predCO  = base(2) + unitsum(t, tcD, dD, G.CO.DPM)  + unitsum(t, tcS, dS, G.CO.SNP);
resMAP  = MAP - predMAP;
resCO   = CO  - predCO;

blkOf    = min(floor(t / tHold + 1e-9) + 1, nBlk);
rmsBlkMAP = zeros(nBlk, 1);
rmsBlkCO  = zeros(nBlk, 1);
for n = 1:nBlk
    m = blkOf == n;
    rmsBlkMAP(n) = sqrt(mean(resMAP(m).^2));
    rmsBlkCO(n)  = sqrt(mean(resCO(m).^2));
end

%% ---- check 2: steady-state map and curvature ----
ssMAP = zeros(nBlk, 1);
ssCO  = zeros(nBlk, 1);
sdMAP = zeros(nBlk, 1);
for n = 1:nBlk
    m = t >= n * tHold - tSS - 1e-9 & t < n * tHold - 1e-9;
    ssMAP(n) = mean(MAP(m));
    ssCO(n)  = mean(CO(m));
    sdMAP(n) = std(MAP(m));
end
noiseSD = median(sdMAP);

dpm = dpmSeq(:);
snp = snpSeq(:);
X1  = [ones(nBlk, 1), dpm, snp];
X2  = [X1, dpm.^2, snp.^2, dpm .* snp];
[bM1, ~,    rM1] = fitls(X1, ssMAP);
[bM2, seM2, ~  ] = fitls(X2, ssMAP);
[bC1, ~,    rC1] = fitls(X1, ssCO);
[bC2, seC2, ~  ] = fitls(X2, ssCO);
tM = bM2(4:6) ./ seM2(4:6);      % t-stats of the quadratic terms
tC = bC2(4:6) ./ seC2(4:6);

%% ---- report ----
fprintf('\nSuperposition over the whole run (FOPTD prediction)\n');
fprintf('  MAP: residual RMS %.3f mmHg   (noise sd in steady windows %.3f)\n', ...
        sqrt(mean(resMAP.^2)), noiseSD);
fprintf('  CO : residual RMS %.3f ml/min/kg\n', sqrt(mean(resCO.^2)));
fprintf('  worst block residual RMS: MAP %.3f, CO %.3f\n', max(rmsBlkMAP), max(rmsBlkCO));

fprintf('\nSteady-state map (%d block ends)\n', nBlk);
fprintf('  intercept at 0/0: MAP %.2f, CO %.2f\n', bM1(1), bC1(1));
fprintf('  MAP gains: DPM %.3f (table %.3f), SNP %.3f (table %.3f)\n', ...
        bM1(2), G.MAP.DPM(2), bM1(3), G.MAP.SNP(2));
fprintf('  CO  gains: DPM %.3f (table %.3f), SNP %.3f (table %.3f)\n', ...
        bC1(2), G.CO.DPM(2), bC1(3), G.CO.SNP(2));
fprintf('  plane-fit RMS: MAP %.3f, CO %.3f\n', rM1, rC1);
fprintf('  quadratic t-stats (DPM^2, SNP^2, DPM*SNP):\n');
fprintf('    MAP: %6.2f %6.2f %6.2f\n', tM);
fprintf('    CO : %6.2f %6.2f %6.2f\n', tC);

if all(abs([tM; tC]) < 2)
    fprintf('\nVerdict: no significant curvature in the steady-state map (all |t| < 2).\n');
else
    fprintf('\nVerdict: significant curvature in the steady-state map. Check the residual table and plots for where it starts.\n');
end

%% ---- plots ----
fig1 = figure('Position', [100 100 1000 650]);
subplot(3, 1, 1);
plot(t_in, u_dpm, 'Color', [0.84 0.15 0.16], 'LineWidth', 1.2); hold on;
plot(t_in, u_snp, 'Color', [0.12 0.18 0.84], 'LineWidth', 1.2); hold off;
ylabel('infusion (\mug/kg/min)'); legend({'DPM', 'SNP'}, 'Location', 'northeast'); grid on;

subplot(3, 1, 2);
plot(t, MAP, 'Color', [0.6 0.6 0.6]); hold on;
plot(t, predMAP, 'k-', 'LineWidth', 1); hold off;
ylabel('MAP (mmHg)'); legend({'Simulink', 'superposition prediction'}, 'Location', 'best'); grid on;

subplot(3, 1, 3);
plot(t, CO, 'Color', [0.6 0.6 0.6]); hold on;
plot(t, predCO, 'k-', 'LineWidth', 1); hold off;
ylabel('CO (ml/min/kg)'); xlabel('time (min)'); grid on;
exportgraphics(fig1, fullfile(figDir, 'linearity_timeseries.pdf'), 'ContentType', 'vector');

fig2 = figure('Position', [100 100 900 380]);
subplot(1, 2, 1);
fitM = X1 * bM1;
plot(fitM, ssMAP, 'o'); hold on;
lo = min([fitM; ssMAP]);  hi = max([fitM; ssMAP]);
plot([lo hi], [lo hi], 'k:'); hold off;
xlabel('plane fit MAP'); ylabel('steady-state MAP'); title('MAP'); grid on;

subplot(1, 2, 2);
fitC = X1 * bC1;
plot(fitC, ssCO, 'o'); hold on;
lo = min([fitC; ssCO]);  hi = max([fitC; ssCO]);
plot([lo hi], [lo hi], 'k:'); hold off;
xlabel('plane fit CO'); ylabel('steady-state CO'); title('CO'); grid on;
exportgraphics(fig2, fullfile(figDir, 'linearity_steady_state.pdf'), 'ContentType', 'vector');

results = struct('dpmLevels', dpmLevels, 'snpLevels', snpLevels, 'dpmSeq', dpmSeq, 'snpSeq', snpSeq, 'tHold', tHold, ...
                 't', t, 'MAP', MAP, 'CO', CO, 'predMAP', predMAP, 'predCO', predCO, ...
                 'ssMAP', ssMAP, 'ssCO', ssCO, 'bMAP', bM1, 'bCO', bC1, ...
                 'tQuadMAP', tM, 'tQuadCO', tC, 'rmsBlkMAP', rmsBlkMAP, 'rmsBlkCO', rmsBlkCO);
save(fullfile(dataDir, 'linearity_results.mat'), 'results');

%% ---- export everything as CSV (easy to load in Python) ----
% Inputs on the simulation time grid, using the same rule as the From Workspace data.
kS     = min(floor(t / tHold + 1e-9) + 1, nBlk);
tInS   = t - (kS - 1) * tHold;
uDPMs  = reshape(dpmSeq(kS), [], 1);
uSNPs  = reshape(snpSeq(kS), [], 1);
earlyS = tInS < tOffset - 1e-9;
uSNPs(earlyS) = reshape(snpPrev(kS(earlyS)), [], 1);

tsTbl = table(t, uDPMs, uSNPs, MAP, CO, predMAP, predCO, resMAP, resCO, blkOf, ...
    'VariableNames', {'t_min', 'DPM_ugkgmin', 'SNP_ugkgmin', 'MAP_mmHg', 'CO_mlminkg', ...
                      'MAP_pred', 'CO_pred', 'MAP_resid', 'CO_resid', 'block'});
writetable(tsTbl, fullfile(dataDir, 'linearity_timeseries.csv'));

blkTbl = table((1:nBlk)', dpm, snp, ssMAP, ssCO, sdMAP, rmsBlkMAP, rmsBlkCO, ...
    'VariableNames', {'block', 'DPM_ugkgmin', 'SNP_ugkgmin', 'MAP_ss_mmHg', 'CO_ss_mlminkg', ...
                      'MAP_noise_sd', 'MAP_resid_rms', 'CO_resid_rms'});
writetable(blkTbl, fullfile(dataDir, 'linearity_blocks.csv'));

fprintf('\nSaved CSV and MAT to %s, PDF to %s:\n', dataDir, figDir);
fprintf('  linearity_timeseries.csv  (every sample: time, inputs, MAP, CO, predictions, residuals)\n');
fprintf('  linearity_blocks.csv      (one row per block: levels, steady-state values, residuals)\n');
fprintf('  linearity_results.mat, linearity_timeseries.pdf, linearity_steady_state.pdf\n');

%% ======================= local functions =======================

function yy = unitsum(t, tc, dU, p)
% Sum of FOPTD step responses for input changes dU at times tc.
% p = [alpha K tau].
yy = zeros(size(t));
for j = 1:numel(tc)
    yy = yy + dU(j) * foptd(t - tc(j), p(1), p(2), p(3));
end
end

function g = foptd(tt, alpha, K, tau)
% Unit-step response of first order plus time delay (eq. 13.4 with A = 1).
g = zeros(size(tt));
m = tt >= alpha;
g(m) = K * (1 - exp(-(tt(m) - alpha) / tau));
end

function [b, se, rmsRes] = fitls(X, y)
% Least squares with standard errors of the coefficients.
b      = X \ y;
r      = y - X * b;
n      = numel(y);
p      = size(X, 2);
s2     = (r' * r) / (n - p);
se     = sqrt(diag(s2 * inv(X' * X)));
rmsRes = sqrt(mean(r.^2));
end

function [t, y] = getsig(out, name)
% Same helper as MIMO/run_drug_MIMO.m: works for timeseries or plain arrays.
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

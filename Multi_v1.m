%% ========================================================================
%  STEP 2 (REFINED): CLEAN CHANNEL FILTERING + EARLY-ONSET SOZ LOCALIZATION
%  Pure MATLAB (No EEGLAB) - Excludes '$' reference channels & isolates onset
%  ========================================================================
clear; clc; close all;

datasetPath = 'D:\iEEG_Multicenter_Dataset';

%% === 1. INSPECT CLINICAL EXCEL METADATA ===
xlsxFiles = dir(fullfile(datasetPath, '*.xlsx'));
if ~isempty(xlsxFiles)
    xlsxPath = fullfile(xlsxFiles(1).folder, xlsxFiles(1).name);
    xlTbl = readtable(xlsxPath);
    fprintf('Excel file: %s | Columns: %s\n', xlsxFiles(1).name, strjoin(xlTbl.Properties.VariableNames, ', '));
end

%% === 2. LOAD RECORDING ===
vhdrFiles = dir(fullfile(datasetPath, '**', '*_ieeg.vhdr'));
sampleVhdr = fullfile(vhdrFiles(1).folder, vhdrFiles(1).name);

[eegFile, nCh, fs, resolution, chNames, binFormat, dataOrient] = parseVhdrComplete(sampleVhdr);
eegFullPath = fullfile(vhdrFiles(1).folder, eegFile);

fid = fopen(eegFullPath, 'r');
if strcmpi(binFormat, 'IEEE_FLOAT_32')
    rawVec = fread(fid, Inf, 'float32=>double');
else
    rawVec = fread(fid, Inf, 'int16=>double');
end
fclose(fid);

nSamples = floor(length(rawVec) / nCh);
rawVec = rawVec(1 : nCh * nSamples);

if strcmpi(dataOrient, 'VECTORIZED')
    rawData = reshape(rawVec, [nSamples, nCh])';
else
    rawData = reshape(rawVec, [nCh, nSamples]);
end
signalMatrix = rawData .* resolution(:);

%% === 3. STRICT BRAIN CHANNEL SELECTION (GOOD STATUS + NO '$' CHANNELS) ===
chanTsvFile = strrep(sampleVhdr, '_ieeg.vhdr', '_channels.tsv');
chanTbl = readtable(chanTsvFile, 'FileType', 'text', 'Delimiter', '\t');

isGood = strcmpi(chanTbl.status, 'good');
isBrainCh = ~startsWith(strtrim(string(chNames)), '$')' & ...
            ismember(upper(string(chanTbl.type)), {'ECOG', 'SEEG'});
validChMask = isGood & isBrainCh;

cleanSig   = signalMatrix(validChMask, :);
cleanNames = chNames(validChMask);
nGood      = size(cleanSig, 1);
fprintf('Retained %d true brain channels (removed bad & $ reference channels).\n', nGood);

%% === 4. FILTERING & CLEAN COMMON AVERAGE REFERENCE ===
bpFilt = designfilt('bandpassiir', 'FilterOrder', 4, ...
    'HalfPowerFrequency1', 1, 'HalfPowerFrequency2', 150, 'SampleRate', fs);
filtSig = filtfilt(bpFilt, cleanSig')';

notchFreqs = [60 120];
for k = 1:length(notchFreqs)
    fNotch = notchFreqs(k);
    notchFilt = designfilt('bandstopiir', 'FilterOrder', 2, ...
        'HalfPowerFrequency1', fNotch-1.5, 'HalfPowerFrequency2', fNotch+1.5, 'SampleRate', fs);
    filtSig = filtfilt(notchFilt, filtSig')';
end

% Clean CAR (computed ONLY over verified brain channels)
carSig = filtSig - mean(filtSig, 1);

%% === 5. FOCUSED EARLY-ONSET WINDOW (0 - 4 SEC AFTER ONSET) ===
eventsTsvFile = strrep(sampleVhdr, '_ieeg.vhdr', '_events.tsv');
evTbl = readtable(eventsTsvFile, 'FileType', 'text', 'Delimiter', '\t');

szOnsetRow = find(contains(lower(string(evTbl.trial_type)), {'sz event', 'onset'}), 1);
onsetSec = evTbl.onset(szOnsetRow);
onsetSample = round(onsetSec * fs);

preWin   = max(1, onsetSample - round(12*fs)) : (onsetSample - round(2*fs));
ictalWin = onsetSample : min(nSamples, onsetSample + round(4*fs) - 1);

%% === 6. HIGH-GAMMA ENERGY + LINE-LENGTH + NETWORK CENTRALITY ===
hgFilt = designfilt('bandpassiir', 'FilterOrder', 4, ...
    'HalfPowerFrequency1', 40, 'HalfPowerFrequency2', 120, 'SampleRate', fs);
hgSig = filtfilt(hgFilt, carSig')';

% Biomarker 1: High-Gamma Power Surge
prePower   = median(hgSig(:, preWin).^2, 2);
ictalPower = mean(hgSig(:, ictalWin).^2, 2);
hgerScore  = log10(ictalPower ./ (prePower + eps));
hgerNorm   = (hgerScore - min(hgerScore)) / (max(hgerScore) - min(hgerScore));

% Biomarker 2: Line-Length Surge
preLL   = mean(abs(diff(hgSig(:, preWin), 1, 2)), 2);
ictalLL = mean(abs(diff(hgSig(:, ictalWin), 1, 2)), 2);
llRatio = ictalLL ./ (preLL + eps);
llNorm  = (llRatio - min(llRatio)) / (max(llRatio) - min(llRatio));

% Biomarker 3: Functional Connectivity (PLV) Node Strength
phaseIctal = angle(hilbert(hgSig(:, ictalWin)')');
adjMatrix  = zeros(nGood, nGood);
for i = 1:nGood
    for j = i+1:nGood
        plv = abs(mean(exp(1i * (phaseIctal(i,:) - phaseIctal(j,:)))));
        adjMatrix(i,j) = plv;
        adjMatrix(j,i) = plv;
    end
end
nodeStrength = sum(adjMatrix, 2);
netNorm      = (nodeStrength - min(nodeStrength)) / (max(nodeStrength) - min(nodeStrength));

% Hybrid SOZ Index
sozIndex = 0.45 * hgerNorm + 0.35 * llNorm + 0.20 * netNorm;

[sortedScores, rankIdx] = sort(sozIndex, 'descend');
fprintf('\n=== REFINED TOP 10 LOCALIZED SOZ CHANNELS ===\n');
topTbl = table((1:10)', cleanNames(rankIdx(1:10))', sortedScores(1:10), ...
    hgerNorm(rankIdx(1:10)), llNorm(rankIdx(1:10)), netNorm(rankIdx(1:10)), ...
    'VariableNames', {'Rank', 'Channel', 'SOZ_Score', 'HighGamma', 'LineLength', 'NetworkHub'});
disp(topTbl);

%% === 7. EVALUATE AUC-ROC AGAINST CLINICAL GROUND TRUTH ===
clinicalSOZ = {'LAT1', 'LAT2', 'LAT6', 'LAT7'};
yTrue = double(ismember(cleanNames, clinicalSOZ))';
[~, ~, ~, AUC] = perfcurve(yTrue, sozIndex, 1);
fprintf('Refined SOZ Localization AUC-ROC on sub-jh101: %.4f\n', AUC);

%% === 8. PLOT & EXPORT BRAINNET VIEWER FILES ===
figure('Name', 'Refined SOZ Localization', 'Color', 'w', 'Position', [100 100 1000 500]);
barh(flip(sortedScores(1:15)), 'FaceColor', [0.18 0.55 0.34]);
yticks(1:15);
yticklabels(flip(cleanNames(rankIdx(1:15))));
xlabel('Refined SOZ Localization Index');
title(sprintf('Top 15 Localized SOZ Contacts (sub-jh101 | AUC = %.3f)', AUC));
grid on;

elecFiles = dir(fullfile(vhdrFiles(1).folder, '*_electrodes.tsv'));
if ~isempty(elecFiles)
    elecTbl = readtable(fullfile(elecFiles(1).folder, elecFiles(1).name), 'FileType', 'text', 'Delimiter', '\t');
    [isFound, locIdx] = ismember(cleanNames, elecTbl.name);
    
    x = str2double(string(elecTbl.x(locIdx(isFound))));
    y = str2double(string(elecTbl.y(locIdx(isFound))));
    z = str2double(string(elecTbl.z(locIdx(isFound))));
    coordValid = ~isnan(x) & ~isnan(y) & ~isnan(z);
    
    validNames  = cleanNames(isFound); validNames = validNames(coordValid);
    validScores = sozIndex(isFound);   validScores = validScores(coordValid);
    x = x(coordValid); y = y(coordValid); z = z(coordValid);
    
    nodeColor = ones(length(validScores), 1);
    nodeColor(validScores >= prctile(validScores, 90)) = 2;
    nodeSize = 1 + 5 * validScores;
    
    nodeFile = fullfile(pwd, 'sub-jh101_SOZ_refined.node');
    fidNode = fopen(nodeFile, 'w');
    for i = 1:length(validScores)
        fprintf(fidNode, '%.4f\t%.4f\t%.4f\t%d\t%.4f\t%s\n', ...
            x(i), y(i), z(i), nodeColor(i), nodeSize(i), validNames{i});
    end
    fclose(fidNode);
    
    subAdj = adjMatrix(isFound, isFound);
    subAdj = subAdj(coordValid, coordValid);
    subAdj(subAdj < prctile(subAdj(:), 85)) = 0;
    
    edgeFile = fullfile(pwd, 'sub-jh101_SOZ_refined.edge');
    writematrix(subAdj, edgeFile, 'Delimiter', 'tab', 'FileType', 'text');
    fprintf('[SUCCESS] Exported BrainNet Viewer files:\n  -> %s\n  -> %s\n', nodeFile, edgeFile);
end

%% === HELPER: PARSE VHDR ===
function [dataFile, nCh, fs, res, chNames, binFormat, dataOrient] = parseVhdrComplete(vhdrPath)
    txt = fileread(vhdrPath);
    lines = splitlines(txt);
    dataFile = ''; nCh = 0; samplingInterval = 1000;
    binFormat = 'IEEE_FLOAT_32'; dataOrient = 'MULTIPLEXED';
    chNames = {}; res = []; inCh = false;
    for i = 1:length(lines)
        line = strtrim(lines{i});
        if isempty(line) || startsWith(line, ';'), continue; end
        if startsWith(line, '['), inCh = strcmpi(line, '[Channel Infos]'); continue; end
        if startsWith(line, 'DataFile='), dataFile = strtrim(extractAfter(line, 'DataFile='));
        elseif startsWith(line, 'BinaryFormat='), binFormat = strtrim(extractAfter(line, 'BinaryFormat='));
        elseif startsWith(line, 'DataOrientation='), dataOrient = strtrim(extractAfter(line, 'DataOrientation='));
        elseif startsWith(line, 'NumberOfChannels='), nCh = str2double(extractAfter(line, 'NumberOfChannels='));
        elseif startsWith(line, 'SamplingInterval='), samplingInterval = str2double(extractAfter(line, 'SamplingInterval='));
        elseif inCh && startsWith(line, 'Ch')
            parts = split(extractAfter(line, '='), ',');
            chNames{end+1} = strtrim(parts{1}); %#ok<AGROW>
            r = str2double(parts{3});
            if isnan(r) || r == 0, r = 1; end
            res(end+1) = r; %#ok<AGROW>
        end
    end
    fs = 1e6 / samplingInterval;
end
%%
xlsxFiles = dir('D:\iEEG_Multicenter_Dataset\**\*.xlsx');
disp(fullfile(xlsxFiles(1).folder, xlsxFiles(1).name));
xlTbl = readtable(fullfile(xlsxFiles(1).folder, xlsxFiles(1).name));
disp(head(xlTbl, 5));


%% ========================================================================
%  STEP 3 (OPTIMIZED): ALL-RUN MULTICENTER SOZ LOCALIZATION & THESIS TABLES
%  Pure MATLAB (No EEGLAB) - Fixes ID matching, event parsing & multi-run fusion
%  ========================================================================

datasetPath = 'D:\iEEG_Multicenter_Dataset';
exportDir   = fullfile(pwd, 'BrainNet_Thesis_Exports_Final');
if ~isfolder(exportDir), mkdir(exportDir); end

%% === 1. LOAD CLINICAL GROUND TRUTH (.XLSX) ===
xlsxPath = fullfile(datasetPath, 'sourcedata', 'clinical_data_summary.xlsx');
xlTbl = readtable(xlsxPath, 'VariableNamingRule', 'preserve');

% Normalize Excel dataset_id ('pt01' -> 'pt1', 'ummc002' -> 'ummc2', 'sub-pt01' -> 'pt1')
xlNormIDs = normalizeSubID(string(xlTbl.dataset_id));

vhdrFiles = dir(fullfile(datasetPath, 'sub-*', '**', '*_ieeg.vhdr'));
fprintf('Found %d total ictal iEEG recordings across dataset.\n', length(vhdrFiles));

allSubRaw  = string(extractBetween({vhdrFiles.name}, 'sub-', '_'));
uniqueSubs = unique(allSubRaw, 'stable');
fprintf('Evaluating %d unique subjects (fusing across all seizure runs per patient)...\n\n', ...
        numel(uniqueSubs));

results = [];   % built incrementally; explicit empty-check on append

%% === 2. LOOP OVER ALL UNIQUE SUBJECTS & FUSE ACROSS ALL THEIR SEIZURE RUNS ===
for s = 1:numel(uniqueSubs)
    subBIDS = uniqueSubs(s);
    subNorm = normalizeSubID(subBIDS);

    matchRow = find(strcmpi(xlNormIDs, subNorm), 1);
    if isempty(matchRow)
        fprintf('[Skip] %-8s: No match in clinical_data_summary.xlsx\n', char(subBIDS));
        continue;
    end

    sozStr = string(xlTbl.soz_contacts(matchRow));
    if ismissing(sozStr) || strlength(strtrim(sozStr)) == 0 || strcmpi(sozStr, "n/a")
        fprintf('[Skip] %-8s: Empty soz_contacts ground truth\n', char(subBIDS));
        continue;
    end
    gtSOZList = upper(expandContactRanges(sozStr));
    gtSOZList = gtSOZList(:);                          % column, for ismember

    % Find ALL runs belonging to this subject
    subRuns = vhdrFiles(strcmpi(allSubRaw, subBIDS));
    if isempty(subRuns)
        fprintf('[Skip] %-8s: No .vhdr runs found.\n', char(subBIDS));
        continue;
    end

    masterNames  = [];        % canonical channel list (from first valid run)
    runScoresMat = [];        % nCh x nValidRuns
    lastAdj      = [];        % adjacency matching masterNames (from first valid run)
    lastFolder   = subRuns(1).folder;

    for r = 1:numel(subRuns)
        vhdrPath = fullfile(subRuns(r).folder, subRuns(r).name);
        try
            % --- A. Parse header & read binary ---
            [eegFile, nCh, fs, resolution, chNames, binFormat, dataOrient] = ...
                parseVhdrComplete(vhdrPath);
            if isempty(chNames) || isempty(resolution) || nCh == 0, continue; end

            eegFullPath = fullfile(subRuns(r).folder, eegFile);
            if ~isfile(eegFullPath), continue; end

            fid = fopen(eegFullPath, 'r');
            switch upper(binFormat)
                case 'IEEE_FLOAT_32', rawVec = fread(fid, Inf, 'float32=>double');
                case 'IEEE_FLOAT_64', rawVec = fread(fid, Inf, 'float64=>double');
                otherwise,            rawVec = fread(fid, Inf, 'int16=>double');
            end
            fclose(fid);

            nSamples = floor(length(rawVec) / nCh);
            if nSamples < round(6 * fs), continue; end     % skip clips < 6 s
            rawVec = rawVec(1 : nCh * nSamples);

            if strcmpi(dataOrient, 'VECTORIZED')
                rawData = reshape(rawVec, [nSamples, nCh])';
            else
                rawData = reshape(rawVec, [nCh, nSamples]);
            end
            resolution(resolution == 0) = 1;               % safety: unscaled ch
            signalMatrix = rawData .* resolution(:);

            % --- B. Filter good brain channels ---
            chanTsvFile = strrep(vhdrPath, '_ieeg.vhdr', '_channels.tsv');
            if ~isfile(chanTsvFile), continue; end
            chanTbl = readtable(chanTsvFile, 'FileType', 'text', ...
                                'Delimiter', '\t', 'VariableNamingRule', 'preserve');

            if height(chanTbl) ~= nCh
                m = min(height(chanTbl), nCh);
                chanTbl      = chanTbl(1:m, :);
                chNames      = chNames(1:m);
                resolution   = resolution(1:m);
                signalMatrix = signalMatrix(1:m, :);
                nCh          = m;
            end

            chanTypes = upper(strtrim(string(chanTbl.type)));
            if any(strcmpi(chanTbl.Properties.VariableNames, 'status'))
                isGood = strcmpi(chanTbl.status, 'good');
            else
                isGood = true(nCh, 1);
            end
            isGood    = isGood(:);
            isBrainCh = ~startsWith(strtrim(string(chNames)), '$')' & ...
                        ismember(chanTypes, {'ECOG', 'SEEG'});
            isBrainCh = isBrainCh(:);
            validChMask = isGood & isBrainCh;

            if sum(validChMask) < 6, continue; end

            cleanSig   = signalMatrix(validChMask, :);
            cleanNames = upper(strtrim(string(chNames(validChMask))));
            cleanNames = cleanNames(:);                    % column canonical
            nGood      = size(cleanSig, 1);

            % --- C. Bandpass (1–150 Hz) + Notch (60/120 Hz) ---
            nyq = fs / 2;
            highCut = min(150, nyq - 5);
            bpFilt = designfilt('bandpassiir', 'FilterOrder', 4, ...
                'HalfPowerFrequency1', 1, 'HalfPowerFrequency2', highCut, 'SampleRate', fs);
            filtSig = filtfilt(bpFilt, cleanSig')';

            for fNotch = [60 120]
                if fNotch < nyq - 2
                    notchFilt = designfilt('bandstopiir', 'FilterOrder', 2, ...
                        'HalfPowerFrequency1', fNotch-1.5, ...
                        'HalfPowerFrequency2', fNotch+1.5, 'SampleRate', fs);
                    filtSig = filtfilt(notchFilt, filtSig')';
                end
            end

            % Local median re-reference (reduces volume conduction on grids)
            carSig = filtSig - median(filtSig, 1);

            % --- D. Robust seizure onset detection from *_events.tsv ---
            eventsTsvFile = strrep(vhdrPath, '_ieeg.vhdr', '_events.tsv');
            if ~isfile(eventsTsvFile), continue; end
            evTbl = readtable(eventsTsvFile, 'FileType', 'text', ...
                              'Delimiter', '\t', 'VariableNamingRule', 'preserve');
            if ~any(strcmpi(evTbl.Properties.VariableNames, 'trial_type')) || ...
               ~any(strcmpi(evTbl.Properties.VariableNames, 'onset')), continue; end

            evTypes = lower(string(evTbl.trial_type));
            onsetCandidates = find( ...
                contains(evTypes, {'sz', 'seizure', 'onset', 'ictal'}) & ...
               ~contains(evTypes, {'end', 'offset', 'post', 'stop'}));

            if isempty(onsetCandidates)
                onsetSec = (nSamples / fs) * 0.35;        % fallback if unannotated
            else
                onsetSec = evTbl.onset(onsetCandidates(1));
            end
            onsetSample = round(onsetSec * fs);

            % --- E. Adaptive pre-ictal / early-ictal windows ---
            preStart = max(1, onsetSample - round(10*fs));
            preEnd   = max(preStart + round(2*fs), onsetSample - round(1*fs));
            ictalEnd = min(nSamples, onsetSample + round(5*fs) - 1);

            if preEnd >= onsetSample || (ictalEnd - onsetSample) < round(2*fs)
                continue;
            end
            preWin   = preStart : preEnd;
            ictalWin = onsetSample : ictalEnd;

            % --- F. Biomarker extraction (high-gamma / ripple band 40–120 Hz) ---
            hgHigh = min(120, nyq - 5);
            hgFilt = designfilt('bandpassiir', 'FilterOrder', 4, ...
                'HalfPowerFrequency1', 40, 'HalfPowerFrequency2', hgHigh, 'SampleRate', fs);
            hgSig = filtfilt(hgFilt, carSig')';

            % 1. High-gamma power surge
            hgerScore = log10(mean(hgSig(:, ictalWin).^2, 2) ./ ...
                             (median(hgSig(:, preWin).^2, 2) + eps));
            hgerNorm  = normalize01(hgerScore);

            % 2. Line-length surge
            llRatio = mean(abs(diff(hgSig(:, ictalWin), 1, 2)), 2) ./ ...
                     (mean(abs(diff(hgSig(:, preWin), 1, 2)), 2) + eps);
            llNorm  = normalize01(llRatio);

            % 3. PLV network hub strength
            phaseIctal = angle(hilbert(hgSig(:, ictalWin)')');
            adjMatrix  = abs(exp(1i * phaseIctal) * exp(-1i * phaseIctal)') / size(phaseIctal, 2);
            adjMatrix(1:nGood+1:end) = 0;
            netNorm = normalize01(sum(adjMatrix, 2));

            runSOZ = 0.45 * hgerNorm + 0.35 * llNorm + 0.20 * netNorm;
            runSOZ = runSOZ(:);                             % force column

            % --- G. Align to canonical master channel list ---
            if isempty(masterNames)
                masterNames  = cleanNames;
                runScoresMat = runSOZ;
                lastAdj      = adjMatrix;
            else
                [isM, locM] = ismember(masterNames, cleanNames);
                alignedScore = nan(numel(masterNames), 1);
                alignedScore(isM) = runSOZ(locM(isM));
                runScoresMat = [runScoresMat, alignedScore]; %#ok<AGROW>
            end

        catch ME
            fprintf('  [RunErr] %s run %d: %s\n', char(subBIDS), r, ME.message);
            continue;
        end
    end

    if isempty(masterNames) || isempty(runScoresMat)
        fprintf('[Skip] %-8s: No valid seizure epochs extracted.\n', char(subBIDS));
        continue;
    end

    % --- H. Fuse across runs: mean SOZ score per channel (ignore missing) ---
    finalSOZ = mean(runScoresMat, 2, 'omitnan');

    yTrue = double(ismember(masterNames, gtSOZList));    % column, matches masterNames
    if sum(yTrue) == 0 || sum(yTrue) == numel(masterNames)
        fprintf('[Skip] %-8s: Ground-truth contacts (%s) mismatch.\n', ...
                char(subBIDS), char(sozStr));
        continue;
    end

    [~, ~, ~, AUC] = perfcurve(yTrue, finalSOZ, 1);

    kTop = max(5, sum(yTrue));
    [~, sortIdx] = sort(finalSOZ, 'descend');
    recallAtK = sum(yTrue(sortIdx(1:min(kTop, numel(masterNames))))) / sum(yTrue);

    newRow = table( ...
        string(subBIDS), ...
        string(xlTbl.clinical_center(matchRow)), ...
        string(xlTbl.modality(matchRow)), ...
        xlTbl.clinical_difficulty(matchRow), ...
        string(xlTbl.outcome(matchRow)), ...
        xlTbl.engel_score(matchRow), ...
        size(runScoresMat, 2), numel(masterNames), sum(yTrue), AUC, recallAtK, ...
        'VariableNames', {'Subject','Center','Modality','Difficulty', ...
                          'Outcome','Engel','RunsFused','TotalCh','SOZ_Ch', ...
                          'AUC_ROC','Recall_TopK'});

    if isempty(results)
        results = newRow;
    else
        results = [results; newRow]; %#ok<AGROW>
    end

    fprintf('[OK] %-8s | Center: %-4s | Runs: %d | Outcome: %-2s | AUC: %.3f | Recall@K: %.2f\n', ...
        char(subBIDS), char(string(xlTbl.clinical_center(matchRow))), ...
        size(runScoresMat, 2), char(string(xlTbl.outcome(matchRow))), AUC, recallAtK);

    exportBrainNetFiles(lastFolder, char(subBIDS), masterNames, ...
                        finalSOZ, lastAdj, exportDir);
end

%% === 3. FINAL THESIS TABLES & STATISTICAL ANALYSIS ===
if isempty(results)
    error('No subjects were successfully evaluated. Check dataset paths and clinical match.');
end

writetable(results, fullfile(exportDir, 'Final_Thesis_Multicenter_Results.csv'));

fprintf('\n====================================================================\n');
fprintf('FINAL THESIS TABLE 1: MULTICENTER & MODALITY GENERALIZATION\n');
fprintf('====================================================================\n');
fprintf('Total Subjects: %d | Mean AUC-ROC: %.3f +/- %.3f | Median AUC: %.3f\n\n', ...
    height(results), mean(results.AUC_ROC), std(results.AUC_ROC), median(results.AUC_ROC));

disp(groupsummary(results, 'Center',   {'mean','std','median'}, {'AUC_ROC','Recall_TopK'}));
disp(groupsummary(results, 'Modality', {'mean','std','median'}, {'AUC_ROC','Recall_TopK'}));

fprintf('====================================================================\n');
fprintf('FINAL THESIS TABLE 2: SURGICAL OUTCOME VALIDATION (ENGEL I vs II-IV)\n');
fprintf('====================================================================\n');
aucS = results.AUC_ROC(strcmpi(results.Outcome, 'S'));
aucF = results.AUC_ROC(strcmpi(results.Outcome, 'F'));

if ~isempty(aucS)
    fprintf('Surgical Success (S, Engel I, n=%d):     Mean AUC = %.3f +/- %.3f | Median = %.3f\n', ...
            numel(aucS), mean(aucS), std(aucS), median(aucS));
end
if ~isempty(aucF)
    fprintf('Surgical Failure (F, Engel II-IV, n=%d): Mean AUC = %.3f +/- %.3f | Median = %.3f\n', ...
            numel(aucF), mean(aucF), std(aucF), median(aucF));
end
if ~isempty(aucS) && ~isempty(aucF)
    fprintf('Wilcoxon Rank-Sum p-value: p = %.4f\n', ranksum(aucS, aucF));
else
    fprintf('Wilcoxon Rank-Sum skipped: need both S and F groups.\n');
end

% --- FINAL THESIS FIGURE: Center / Modality / Outcome comparisons ---
figure('Name', 'Final Multicenter Thesis Results', 'Color', 'w', ...
       'Position', [100 100 1500 480]);

subplot(1, 3, 1);
boxchart(categorical(results.Center), results.AUC_ROC, ...
         'BoxFaceColor', [0.20 0.50 0.75]);
yline(0.5, '--r', 'Chance (0.50)');
ylabel('SOZ Localization AUC-ROC');
title('Center Generalization');
ylim([0.3 1.05]); grid on;

subplot(1, 3, 2);
boxchart(categorical(results.Modality), results.AUC_ROC, ...
         'BoxFaceColor', [0.65 0.35 0.75]);
yline(0.5, '--r', 'Chance (0.50)');
ylabel('SOZ Localization AUC-ROC');
title('Modality: ECoG vs sEEG');
ylim([0.3 1.05]); grid on;

subplot(1, 3, 3);
validOut = ismember(results.Outcome, ["S", "F"]);
if any(validOut)
    boxchart(categorical(results.Outcome(validOut)), ...
             results.AUC_ROC(validOut), ...
             'BoxFaceColor', [0.18 0.60 0.40]);
    yline(0.5, '--r', 'Chance (0.50)');
    ylabel('SOZ Localization AUC-ROC');
    xlabel('Surgical Outcome (S = Seizure-Free | F = Failure)');
    title('AUC vs Post-Surgical Outcome');
    ylim([0.3 1.05]); grid on;
end

%% ============================ HELPER FNS ============================
function normID = normalizeSubID(idStr)
    % 'pt01' -> 'pt1', 'ummc002' -> 'ummc2', 'sub-pt01' -> 'pt1'
    idStr = lower(strtrim(erase(string(idStr), '-')));
    idStr = regexprep(idStr, '^sub', '');
    normID = regexprep(idStr, '([a-z]+)0+(\d+)', '$1$2');
end

function out = normalize01(v)
    rngVal = max(v) - min(v);
    if rngVal < eps
        out = zeros(size(v));
    else
        out = (v - min(v)) / rngVal;
    end
end

function expanded = expandContactRanges(rawStr)
    % 'PD1-4; AD1-4; ATT1-2' -> ["PD1";"PD2";"PD3";"PD4";"AD1";...]
    tokens = regexp(char(rawStr), '[,;:\s]+', 'split');
    expanded = {};
    for t = 1:numel(tokens)
        tok = strtrim(tokens{t});
        if isempty(tok), continue; end
        m = regexp(tok, '^([A-Za-z$]+)(\d+)-(\d+)$', 'tokens');
        if ~isempty(m)
            prefix = m{1}{1};
            sNum   = str2double(m{1}{2});
            eNum   = str2double(m{1}{3});
            for k = min(sNum, eNum):max(sNum, eNum)
                expanded{end+1} = sprintf('%s%d', prefix, k); %#ok<AGROW>
            end
        else
            expanded{end+1} = tok; %#ok<AGROW>
        end
    end
    expanded = unique(string(expanded));
end

function exportBrainNetFiles(subFolder, subBIDS, cleanNames, sozIndex, adjMatrix, exportDir)
    elecFiles = dir(fullfile(subFolder, '*_electrodes.tsv'));
    if isempty(elecFiles), return; end

    elecTbl = readtable(fullfile(elecFiles(1).folder, elecFiles(1).name), ...
                        'FileType', 'text', 'Delimiter', '\t', ...
                        'VariableNamingRule', 'preserve');

    [isFound, locIdx] = ismember(cleanNames(:), ...
                                 upper(strtrim(string(elecTbl.name(:)))));
    if sum(isFound) < 5, return; end

    x = str2double(string(elecTbl.x(locIdx(isFound))));
    y = str2double(string(elecTbl.y(locIdx(isFound))));
    z = str2double(string(elecTbl.z(locIdx(isFound))));

    coordValid = ~isnan(x) & ~isnan(y) & ~isnan(z);
    if sum(coordValid) < 5, return; end

    vNames  = cleanNames(:); vNames = vNames(isFound);  vNames = vNames(coordValid);
    vScores = sozIndex(:);   vScores = vScores(isFound); vScores = vScores(coordValid);
    x = x(coordValid); y = y(coordValid); z = z(coordValid);

    nodeColor = ones(numel(vScores), 1);
    nodeColor(vScores >= prctile(vScores, 90)) = 2;
    nodeSize  = 1 + 5 * vScores;

    fidNode = fopen(fullfile(exportDir, sprintf('sub-%s.node', subBIDS)), 'w');
    for i = 1:numel(vScores)
        fprintf(fidNode, '%.4f\t%.4f\t%.4f\t%d\t%.4f\t%s\n', ...
                x(i), y(i), z(i), nodeColor(i), nodeSize(i), char(vNames(i)));
    end
    fclose(fidNode);

    if size(adjMatrix, 1) == numel(cleanNames)
        subAdj = adjMatrix(isFound, isFound);
        subAdj = subAdj(coordValid, coordValid);
        subAdj(subAdj < prctile(subAdj(:), 85)) = 0;
        writematrix(subAdj, fullfile(exportDir, sprintf('sub-%s.edge', subBIDS)), ...
                    'Delimiter', 'tab', 'FileType', 'text');
    end
end

function [dataFile, nCh, fs, res, chNames, binFormat, dataOrient] = parseVhdrComplete(vhdrPath)
    txt   = fileread(vhdrPath);
    lines = splitlines(txt);

    dataFile         = '';
    nCh              = 0;
    samplingInterval = 1000;
    binFormat        = 'IEEE_FLOAT_32';
    dataOrient       = 'MULTIPLEXED';
    chNames          = {};
    res              = [];
    inCh             = false;

    for i = 1:numel(lines)
        line = strtrim(char(lines{i}));
        if isempty(line) || startsWith(line, ';'), continue; end

        if startsWith(line, '[')
            inCh = strcmpi(line, '[Channel Infos]');
            continue;
        end

        if     startsWith(line, 'DataFile='),          dataFile         = strtrim(extractAfter(line, 'DataFile='));
        elseif startsWith(line, 'BinaryFormat='),      binFormat        = strtrim(extractAfter(line, 'BinaryFormat='));
        elseif startsWith(line, 'DataOrientation='),   dataOrient       = strtrim(extractAfter(line, 'DataOrientation='));
        elseif startsWith(line, 'NumberOfChannels='),  nCh              = str2double(extractAfter(line, 'NumberOfChannels='));
        elseif startsWith(line, 'SamplingInterval='),  samplingInterval = str2double(extractAfter(line, 'SamplingInterval='));
        elseif inCh && startsWith(line, 'Ch')
            parts = split(extractAfter(line, '='), ',');
            if numel(parts) >= 3
                chNames{end+1} = char(strtrim(parts{1}));           %#ok<AGROW>
                r = str2double(strtrim(parts{3}));
                if isnan(r) || r == 0, r = 1; end
                res(end+1) = r;                                     %#ok<AGROW>
            end
        end
    end

    fs = 1e6 / samplingInterval;
end
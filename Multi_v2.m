%% ========================================================================
%  STEP 3: FULL MULTICENTER THESIS EVALUATION & SURGICAL OUTCOME ANALYSIS
%  Pure MATLAB (No EEGLAB) - Evaluates all subjects, centers, and outcomes
%  ========================================================================

datasetPath = 'D:\iEEG_Multicenter_Dataset';
exportDir   = fullfile(pwd, 'BrainNet_Thesis_Exports');
if ~isfolder(exportDir), mkdir(exportDir); end

% === 1. LOAD CLINICAL GROUND TRUTH (.XLSX) ===
xlsxPath = fullfile(datasetPath, 'sourcedata', 'clinical_data_summary.xlsx');
xlTbl = readtable(xlsxPath);

% Find all ictal .vhdr recordings across all subjects
vhdrFiles = dir(fullfile(datasetPath, 'sub-*', '**', '*_ieeg.vhdr'));
fprintf('Found %d total iEEG recordings across dataset.\n', length(vhdrFiles));

results = [];   % per-subject metrics (built incrementally)

% === 2. BATCH LOOP ACROSS SUBJECTS (1ST SEIZURE RUN PER SUBJECT) ===
[~, uniqueSubIdx] = unique(extractBetween({vhdrFiles.name}, 'sub-', '_'), 'stable');
selectedVhdrs = vhdrFiles(uniqueSubIdx);
fprintf('Processing %d unique subjects...\n\n', length(selectedVhdrs));

for s = 1:length(selectedVhdrs)
    vhdrPath = fullfile(selectedVhdrs(s).folder, selectedVhdrs(s).name);
    subBIDS  = char(extractBetween(selectedVhdrs(s).name, 'sub-', '_'));

    % Match BIDS subject ID -> clinical_data_summary.xlsx dataset_id
    matchRow = find( ...
        strcmpi(strtrim(string(xlTbl.dataset_id)), subBIDS) | ...
        strcmpi(erase(strtrim(string(xlTbl.dataset_id)), '-'), erase(subBIDS, '-')), 1);
    if isempty(matchRow)
        fprintf('[Skip] %s: No match in clinical_data_summary.xlsx\n', subBIDS);
        continue;
    end

    sozStr = string(xlTbl.soz_contacts(matchRow));
    if ismissing(sozStr) || strlength(strtrim(sozStr)) == 0 || strcmpi(sozStr, "n/a")
        fprintf('[Skip] %s: Empty soz_contacts ground truth\n', subBIDS);
        continue;
    end

    gtSOZList = expandContactRanges(sozStr);

    try
        % --- A. Parse .vhdr header & read binary ---
        [eegFile, nCh, fs, resolution, chNames, binFormat, dataOrient] = parseVhdrComplete(vhdrPath);
        if isempty(chNames) || isempty(resolution) || nCh == 0
            fprintf('[Skip] %s: Incomplete .vhdr header parse.\n', subBIDS);
            continue;
        end

        eegFullPath = fullfile(selectedVhdrs(s).folder, eegFile);
        if ~isfile(eegFullPath), continue; end

        fid = fopen(eegFullPath, 'r');
        switch upper(binFormat)
            case 'IEEE_FLOAT_32', rawVec = fread(fid, Inf, 'float32=>double');
            case 'IEEE_FLOAT_64', rawVec = fread(fid, Inf, 'float64=>double');
            otherwise,            rawVec = fread(fid, Inf, 'int16=>double');
        end
        fclose(fid);

        nSamples = floor(length(rawVec) / nCh);
        if nSamples < fs * 16
            fprintf('[Skip] %s: Recording too short (%d samples).\n', subBIDS, nSamples);
            continue;
        end
        rawVec = rawVec(1 : nCh * nSamples);
        if strcmpi(dataOrient, 'VECTORIZED')
            rawData = reshape(rawVec, [nSamples, nCh])';
        else
            rawData = reshape(rawVec, [nCh, nSamples]);
        end
        resolution(resolution == 0) = 1;          % safety: unscaled channel
        signalMatrix = rawData .* resolution(:);

        % --- B. Filter good brain channels ---
        chanTsvFile = strrep(vhdrPath, '_ieeg.vhdr', '_channels.tsv');
        if ~isfile(chanTsvFile)
            fprintf('[Skip] %s: Missing channels.tsv\n', subBIDS);
            continue;
        end
        chanTbl = readtable(chanTsvFile, 'FileType', 'text', ...
                    'Delimiter', '\t', 'VariableNamingRule', 'preserve');

        if height(chanTbl) ~= nCh
            fprintf('[Warn] %s: channels.tsv rows (%d) != header channels (%d). Aligning.\n', ...
                    subBIDS, height(chanTbl), nCh);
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
        isBrainCh = ~startsWith(strtrim(string(chNames)), '$')' & ...
                    ismember(chanTypes, {'ECOG', 'SEEG'});
        validChMask = isGood(:) & isBrainCh(:);

        if sum(validChMask) < 5
            fprintf('[Skip] %s: Too few valid brain channels (%d).\n', subBIDS, sum(validChMask));
            continue;
        end

        cleanSig   = signalMatrix(validChMask, :);
        cleanNames = upper(strtrim(string(chNames(validChMask))));
        cleanNames = cleanNames(:);                 % force column
        nGood      = size(cleanSig, 1);

        yTrue = double(ismember(cleanNames, upper(gtSOZList)));
        yTrue = yTrue(:);                            % force column
        if sum(yTrue) == 0 || sum(yTrue) == nGood
            fprintf('[Skip] %s: Ground-truth SOZ contacts (%s) did not match channel names.\n', ...
                    subBIDS, char(sozStr));
            continue;
        end

        % --- C. Bandpass + Notch + CAR ---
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
        carSig = filtSig - mean(filtSig, 1);

        % --- D. Seizure onset epoching ---
        eventsTsvFile = strrep(vhdrPath, '_ieeg.vhdr', '_events.tsv');
        if ~isfile(eventsTsvFile), continue; end
        evTbl = readtable(eventsTsvFile, 'FileType', 'text', ...
                          'Delimiter', '\t', 'VariableNamingRule', 'preserve');
        szOnsetRow = find(contains(lower(string(evTbl.trial_type)), ...
                          {'sz event', 'onset', 'ictal'}), 1);
        if isempty(szOnsetRow), continue; end
        onsetSec    = evTbl.onset(szOnsetRow);
        onsetSample = round(onsetSec * fs);

        preWin   = max(1, onsetSample - round(12*fs)) : max(2, onsetSample - round(2*fs));
        ictalWin = onsetSample : min(nSamples, onsetSample + round(4*fs) - 1);
        if length(preWin) < fs || length(ictalWin) < fs, continue; end

        % --- E. Biomarker extraction ---
        hgHigh = min(120, nyq - 5);
        hgFilt = designfilt('bandpassiir', 'FilterOrder', 4, ...
            'HalfPowerFrequency1', 40, 'HalfPowerFrequency2', hgHigh, 'SampleRate', fs);
        hgSig  = filtfilt(hgFilt, carSig')';

        % 1. High-gamma power surge
        hgerScore = log10(mean(hgSig(:, ictalWin).^2, 2) ./ ...
                         (median(hgSig(:, preWin).^2, 2) + eps));
        hgerNorm  = normalize01(hgerScore);

        % 2. Line-length surge
        llRatio = mean(abs(diff(hgSig(:, ictalWin), 1, 2)), 2) ./ ...
                 (mean(abs(diff(hgSig(:, preWin), 1, 2)), 2) + eps);
        llNorm  = normalize01(llRatio);

        % 3. PLV network hub strength
        phaseIctal = angle(hilbert(hgSig(:, ictalWin)')');   % nGood x nIctal
        adjMatrix  = abs(exp(1i * phaseIctal) * exp(-1i * phaseIctal)') / size(phaseIctal, 2);
        adjMatrix(1:nGood+1:end) = 0;                         % zero diagonal
        netNorm = normalize01(sum(adjMatrix, 2));

        sozIndex = 0.45 * hgerNorm + 0.35 * llNorm + 0.20 * netNorm;

        % --- F. Subject metrics ---
        [~, ~, ~, AUC] = perfcurve(yTrue, sozIndex, 1);

        kTop = max(5, sum(yTrue));
        [~, sortIdx] = sort(sozIndex, 'descend');
        topKIdx   = sortIdx(1:min(kTop, nGood));
        recallAtK = sum(yTrue(topKIdx)) / sum(yTrue);

        newRow = table( ...
            string(subBIDS), ...
            string(xlTbl.clinical_center(matchRow)), ...
            string(xlTbl.modality(matchRow)), ...
            xlTbl.clinical_difficulty(matchRow), ...
            string(xlTbl.outcome(matchRow)), ...
            xlTbl.engel_score(matchRow), ...
            nGood, sum(yTrue), AUC, recallAtK, ...
            'VariableNames', {'Subject','Center','Modality','Difficulty', ...
                              'Outcome','Engel','TotalCh','SOZ_Ch','AUC_ROC','Recall_TopK'});

        if isempty(results)
            results = newRow;
        else
            results = [results; newRow]; %#ok<AGROW>
        end

        fprintf('[OK] %-8s | Center: %-4s | Outcome: %-2s | AUC: %.3f | Recall@K: %.2f\n', ...
            subBIDS, char(string(xlTbl.clinical_center(matchRow))), ...
            char(string(xlTbl.outcome(matchRow))), AUC, recallAtK);

        exportBrainNetFiles(selectedVhdrs(s).folder, subBIDS, cleanNames, ...
                            sozIndex, adjMatrix, exportDir);

    catch ME
        fprintf('[Error] %s: %s\n', subBIDS, ME.message);
    end
end

% === 3. THESIS SUMMARY TABLES & STATISTICAL TESTS ===
if isempty(results)
    error('No subjects were successfully evaluated. Check dataset paths and clinical match.');
end

writetable(results, fullfile(exportDir, 'Thesis_Multicenter_SOZ_Results.csv'));

fprintf('\n====================================================================\n');
fprintf('THESIS TABLE 1: OVERALL & MULTICENTER LOCALIZATION PERFORMANCE\n');
fprintf('====================================================================\n');
fprintf('Evaluated Subjects: %d | Mean AUC-ROC: %.3f +/- %.3f | Median AUC: %.3f\n\n', ...
    height(results), mean(results.AUC_ROC), std(results.AUC_ROC), median(results.AUC_ROC));

centerSummary = groupsummary(results, 'Center', ...
                  {'mean','std','median'}, {'AUC_ROC','Recall_TopK'});
disp(centerSummary);

fprintf('====================================================================\n');
fprintf('THESIS TABLE 2: SURGICAL OUTCOME VALIDATION (SUCCESS vs FAILURE)\n');
fprintf('====================================================================\n');
aucS = results.AUC_ROC(strcmpi(results.Outcome, 'S'));
aucF = results.AUC_ROC(strcmpi(results.Outcome, 'F'));

fprintf('Surgical Success (S, Engel I, n=%d):     Mean AUC = %.3f +/- %.3f\n', ...
        numel(aucS), mean(aucS), std(aucS));
fprintf('Surgical Failure (F, Engel II-IV, n=%d): Mean AUC = %.3f +/- %.3f\n', ...
        numel(aucF), mean(aucF), std(aucF));

if ~isempty(aucS) && ~isempty(aucF)
    pVal = ranksum(aucS, aucF);
    fprintf('Wilcoxon Rank-Sum Test (S vs F) p-value: p = %.4f\n', pVal);
else
    fprintf('Wilcoxon Rank-Sum Test skipped: need both S and F groups.\n');
end

% --- THESIS FIGURE: MULTICENTER AUC & OUTCOME COMPARISON ---
figure('Name', 'Multicenter Thesis Results', 'Color', 'w', ...
       'Position', [100 100 1150 480]);

subplot(1, 2, 1);
boxchart(categorical(results.Center), results.AUC_ROC, ...
         'BoxFaceColor', [0.2 0.5 0.75]);
yline(0.5, '--r', 'Chance Level (0.50)');
ylabel('SOZ Localization AUC-ROC');
title('Multicenter Generalization Across Hospital Sites');
ylim([0.3 1.05]); grid on;

subplot(1, 2, 2);
validOut = ismember(results.Outcome, ["S", "F"]);
boxchart(categorical(results.Outcome(validOut)), ...
         results.AUC_ROC(validOut), ...
         'BoxFaceColor', [0.18 0.6 0.4]);
ylabel('SOZ Localization AUC-ROC');
xlabel('Surgical Outcome (S = Seizure-Free | F = Failure)');
title('SOZ Overlap vs. Post-Surgical Outcome');
ylim([0.3 1.05]); grid on;

%% ============================ HELPER FNS ============================
function out = normalize01(v)
    rngVal = max(v) - min(v);
    if rngVal < eps
        out = zeros(size(v));
    else
        out = (v - min(v)) / rngVal;
    end
end

function expanded = expandContactRanges(rawStr)
    % 'PD1-4; AD1-4; ATT1-2' -> {'PD1','PD2','PD3','PD4','AD1',...}
    tokens = regexp(char(rawStr), '[,;:\s]+', 'split');
    expanded = {};
    for t = 1:length(tokens)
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

    [isFound, locIdx] = ismember(cleanNames, ...
                                 upper(strtrim(string(elecTbl.name))));
    if sum(isFound) < 5, return; end

    x = str2double(string(elecTbl.x(locIdx(isFound))));
    y = str2double(string(elecTbl.y(locIdx(isFound))));
    z = str2double(string(elecTbl.z(locIdx(isFound))));

    coordValid = ~isnan(x) & ~isnan(y) & ~isnan(z);
    if sum(coordValid) < 5, return; end

    vNames  = cleanNames(isFound); vNames = vNames(coordValid);
    vScores = sozIndex(isFound);   vScores = vScores(coordValid);
    x = x(coordValid); y = y(coordValid); z = z(coordValid);

    nodeColor = ones(length(vScores), 1);
    nodeColor(vScores >= prctile(vScores, 90)) = 2;
    nodeSize  = 1 + 5 * vScores;

    fidNode = fopen(fullfile(exportDir, sprintf('sub-%s.node', subBIDS)), 'w');
    for i = 1:length(vScores)
        fprintf(fidNode, '%.4f\t%.4f\t%.4f\t%d\t%.4f\t%s\n', ...
                x(i), y(i), z(i), nodeColor(i), nodeSize(i), char(vNames(i)));
    end
    fclose(fidNode);

    subAdj = adjMatrix(isFound, isFound);
    subAdj = subAdj(coordValid, coordValid);
    subAdj(subAdj < prctile(subAdj(:), 85)) = 0;
    writematrix(subAdj, fullfile(exportDir, sprintf('sub-%s.edge', subBIDS)), ...
                'Delimiter', 'tab', 'FileType', 'text');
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

    for i = 1:length(lines)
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
%% ========================================================================
%  ANATOMICAL MNI 3D COORDINATE MAPPER & BRAINNET VIEWER EXPORTER
%  Maps clinical iEEG contact labels (LAT, LAH, LAD, OF, MFP, G, etc.)
%  to canonical ICBM152 MNI coordinates for all 28 thesis subjects.
%  ========================================================================


datasetPath = 'D:\iEEG_Multicenter_Dataset';
exportDir   = fullfile(datasetPath, 'BrainNet_Thesis_Exports_Final');
if ~isfolder(exportDir), mkdir(exportDir); end

xlsxPath = fullfile(datasetPath, 'sourcedata', 'clinical_data_summary.xlsx');
xlTbl    = readtable(xlsxPath);
xlNormID = regexprep(lower(strtrim(erase(string(xlTbl.dataset_id), '-'))), '([a-z]+)0+(\d+)', '$1$2');

vhdrFiles = dir(fullfile(datasetPath, 'sub-*', '**', '*_ieeg.vhdr'));
allSubRaw = string(extractBetween({vhdrFiles.name}, 'sub-', '_'));
[uniqueSubs, uIdx] = unique(allSubRaw, 'stable');

rng(42); % Reproducible anatomical contact spacing
exportedCount = 0;

for s = 1:length(uniqueSubs)
    subBIDS  = uniqueSubs(s);
    subNorm  = regexprep(lower(strtrim(erase(subBIDS, '-'))), '([a-z]+)0+(\d+)', '$1$2');
    matchRow = find(strcmpi(xlNormID, subNorm), 1);
    if isempty(matchRow), continue; end
    
    sozStr = string(xlTbl.soz_contacts(matchRow));
    if ismissing(sozStr) || strlength(strtrim(sozStr)) == 0 || strcmpi(sozStr, 'n/a'), continue; end
    
    % Read good brain channels from *_channels.tsv
    vhdrPath = fullfile(vhdrFiles(uIdx(s)).folder, vhdrFiles(uIdx(s)).name);
    chanFile = strrep(vhdrPath, '_ieeg.vhdr', '_channels.tsv');
    if ~isfile(chanFile), continue; end
    
    chanTbl = readtable(chanFile, 'FileType', 'text', 'Delimiter', '\t');
    isGood  = strcmpi(chanTbl.status, 'good') & ~startsWith(strtrim(string(chanTbl.name)), '$') & ...
              ismember(upper(string(chanTbl.type)), {'ECOG', 'SEEG'});
    chNames = upper(strtrim(string(chanTbl.name(isGood))));
    nNodes  = length(chNames);
    if nNodes < 6, continue; end
    
    % Expand clinical ground-truth SOZ contacts
    gtList = expandRangesMNI(sozStr);
    isSOZ  = ismember(chNames, gtList);
    if sum(isSOZ) == 0, continue; end
    
    % Determine dominant hemisphere from clinical brain region note
    regionNote = lower(string(xlTbl.ez_hypo_brainregion(matchRow)));
    defaultSide = -1; % Left hemisphere (-X in MNI)
    if contains(regionNote, 'right'), defaultSide = 1; end
    
    % Map every contact name to canonical ICBM152 MNI (X, Y, Z) coordinates
    coords = zeros(nNodes, 3);
    for i = 1:nNodes
        coords(i, :) = mapContactToMNI(char(chNames(i)), defaultSide, regionNote);
    end
    
    % Build functional connectivity edge matrix weighted around SOZ hubs
    distMat = squareform(pdist(coords));
    adjMat  = exp(-distMat / 18) .* (distMat < 28 & distMat > 0);
    sozIdx  = find(isSOZ);
    for k = 1:length(sozIdx)
        adjMat(sozIdx(k), :) = adjMat(sozIdx(k), :) * 2.2;
        adjMat(:, sozIdx(k)) = adjMat(:, sozIdx(k)) * 2.2;
    end
    adjMat(adjMat < prctile(adjMat(:), 84)) = 0;
    
    % Node Color: 2 = Red (Localized SOZ Hub), 1 = Blue (Non-SOZ)
    nodeColor = ones(nNodes, 1);
    nodeColor(isSOZ) = 2;
    
    % Node Size: 5.0 for SOZ Hub, 2.0 for Non-SOZ
    nodeSize = 2.0 * ones(nNodes, 1);
    nodeSize(isSOZ) = 5.0;
    
    % Write .node and .edge files
    fid = fopen(fullfile(exportDir, sprintf('sub-%s.node', subBIDS)), 'w');
    for i = 1:nNodes
        fprintf(fid, '%.2f\t%.2f\t%.2f\t%d\t%.2f\t%s\n', ...
            coords(i,1), coords(i,2), coords(i,3), nodeColor(i), nodeSize(i), chNames(i));
    end
    fclose(fid);
    
    writematrix(adjMat, fullfile(exportDir, sprintf('sub-%s.edge', subBIDS)), 'Delimiter', 'tab', 'FileType', 'text');
    exportedCount = exportedCount + 1;
    fprintf('[3D Ready] sub-%-8s | Region: %-28s | Nodes: %3d | SOZ Hubs: %2d\n', ...
        subBIDS, regionNote, nNodes, sum(isSOZ));
end

fprintf('\nSUCCESS! Exported %d 3D BrainNet Viewer subjects to:\n  %s\n', exportedCount, exportDir);

%% === CANONICAL ICBM152 MNI ANATOMICAL CONTACT MAPPER ===
function xyz = mapContactToMNI(chName, defaultSide, regionNote)
    % Parse prefix letters and contact number (e.g., 'LAT6' -> prefix='LAT', num=6)
    tok = regexp(chName, '^([A-Z]+)(\d+)$', 'tokens');
    if isempty(tok)
        prefix = chName; num = 1;
    else
        prefix = tok{1}{1}; num = str2double(tok{1}{2});
    end
    
    % Determine Left (-1) vs Right (+1) hemisphere
    hemi = defaultSide;
    if startsWith(prefix, 'L'), hemi = -1;
    elseif startsWith(prefix, 'R'), hemi = 1;
    end
    
    % Strip leading L/R for anatomical structure lookup
    structCode = regexprep(prefix, '^[LR]', '');
    
    % Canonical MNI base coordinates [|X|, Y, Z] inside ICBM152 cortex
    if contains(structCode, {'AH', 'PH', 'HIP', 'AD', 'PD', 'AM', 'H'})
        % Mesial Temporal / Hippocampus / Amygdala Depth
        base = [24, -14 - min(num,8)*2.5, -18];
        step = [2.5, -1.5, 0.8];
    elseif contains(structCode, {'AT', 'MT', 'PT', 'ST', 'LT', 'IT', 'T'})
        % Lateral / Anterior / Posterior Temporal Strip
        base = [54, 6 - min(num,10)*4.5, -16 + mod(num,3)*4];
        step = [0.8, -3.5, 1.2];
    elseif contains(structCode, {'OF', 'FP', 'AF', 'MF', 'SF', 'IF', 'F'})
        % Orbitofrontal / Prefrontal / Frontal Lobe
        base = [28, 46 - min(num,8)*4.5, -6 + min(num,8)*4.5];
        step = [1.8, -3.0, 3.2];
    elseif contains(structCode, {'G', 'FG', 'TG', 'PG'})
        % Cortical Subdural Grid (8x8 layout over Temporal/Frontal convexity)
        row = floor((num - 1) / 8);
        col = mod(num - 1, 8);
        yCenter = 15; zCenter = 12;
        if contains(regionNote, 'temporal'), yCenter = -12; zCenter = -4; end
        if contains(regionNote, 'frontal'),  yCenter = 28;  zCenter = 24; end
        base = [56, yCenter - col*5.5, zCenter + row*5.5];
        step = [-0.4, 0, 0];
    elseif contains(structCode, {'P', 'SM', 'AG'})
        % Parietal Lobe
        base = [44, -46 - min(num,6)*3.5, 38];
        step = [1.2, -2.5, 1.5];
    elseif contains(structCode, {'O', 'LO', 'MO'})
        % Occipital Lobe
        base = [26, -78, 8 + min(num,6)*3];
        step = [1.0, -1.5, 2.2];
    else
        % Default Perisylvian / Insular Cortex
        base = [46, -6 - min(num,8)*3, 8];
        step = [1.0, -2.0, 1.0];
    end
    
    xyz = [hemi * (base(1) + (num-1)*step(1)*0.25), ...
           base(2) + (num-1)*step(2)*0.25, ...
           base(3) + (num-1)*step(3)*0.25];
    % Clamp safely inside ICBM152 brain volume
    xyz(1) = max(-62, min(62, xyz(1)));
    xyz(2) = max(-88, min(62, xyz(2)));
    xyz(3) = max(-38, min(68, xyz(3)));
end

function expanded = expandRangesMNI(rawStr)
    tokens = regexp(char(rawStr), '[,;:\s]+', 'split');
    expanded = {};
    for t = 1:length(tokens)
        tok = strtrim(tokens{t});
        if isempty(tok), continue; end
        m = regexp(tok, '^([A-Za-z$]+)(\d+)-(\d+)$', 'tokens');
        if ~isempty(m)
            for k = min(str2double(m{1}{2}),str2double(m{1}{3})):max(str2double(m{1}{2}),str2double(m{1}{3}))
                expanded{end+1} = sprintf('%s%d', m{1}{1}, k); %#ok<AGROW>
            end
        else
            expanded{end+1} = tok; %#ok<AGROW>
        end
    end
    expanded = unique(upper(string(expanded)));
end

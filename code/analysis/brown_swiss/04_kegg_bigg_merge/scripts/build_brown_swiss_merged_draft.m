%% Brown Swiss homology + KEGG merge through the historical KEGG-to-BiGG workflow
% Builds the Brown Swiss equivalents of the original iCow V1-V3 stages:
%   V1: strict reciprocal Recon3D homology seed (annotation arrays repaired)
%   V2: KEGG reactions mapped to BiGG reaction/metabolite identifiers
%   V3: remaining non-glycan KEGG reactions retained with compounds mapped
%       to BiGG/ModelSEED identifiers wherever the historical workflow did so
%
% The historical network definitions and compound mappings are reused, but
% every newly added GPR and bound comes from the Brown Swiss KEGG105 model.
% Historical NP_/XP_ GPRs are never imported.

clearvars;

scriptDir = fileparts(mfilename('fullpath'));
baseDir = fileparts(scriptDir);
resultDir = fullfile(baseDir, 'results');
brownSwissDir = fileparts(baseDir);

strictFile = fullfile(brownSwissDir, '02_draft_reconstruction', 'results', ...
    'BrownSwiss_Recon3D_homology_best_reciprocal.mat');
keggFile = fullfile(brownSwissDir, '03_kegg_reconstruction', 'results', ...
    'BrownSwiss_KEGG105_GEM.mat');
mappingDir = fullfile(getenv('ICOW_STUDY_INPUTS'), 'brown_swiss');
workspaceFile = fullfile(mappingDir, 'mapping.tsv');
donorV3File = fullfile(getenv('ICOW_STUDY_INPUTS'), 'checkpoints', 'iCowV3.mat');
reconTemplateFile = fullfile(brownSwissDir, '02_draft_reconstruction', ...
    'inputs', 'reconLociUpdated.mat');
ravenDir = getenv('RAVEN_ROOT');

requiredFiles = {strictFile; keggFile; workspaceFile; donorV3File; reconTemplateFile};
for i = 1:numel(requiredFiles)
    assert(isfile(requiredFiles{i}), 'Missing required input: %s', requiredFiles{i});
end
assert(isfolder(ravenDir), 'RAVEN directory is missing: %s', ravenDir);
if ~isfolder(resultDir)
    mkdir(resultDir);
end
addpath(genpath(ravenDir));

strictData = load(strictFile, 'brownSwissHomologyStrict');
keggData = load(keggFile, 'brownSwissKegg');
mappingRows = readtable(workspaceFile, 'FileType','text','Delimiter','\t','TextType','string');
mappingData.KEGGIDs = cellstr(mappingRows.kegg);
mappingData.Kegg2BiggPresentUnique.id = cellstr(mappingRows.bigg);
mappingData.all_formulasUnique = cellstr(mappingRows.formula);
retained = readtable(fullfile(mappingDir, 'retained_ids.tsv'), 'FileType','text','Delimiter','\t','TextType','string');
mappingData.KEGG2BeMapped = cellstr(retained.kegg);
original = readtable(fullfile(mappingDir, 'original_kegg_evidence.tsv'), 'FileType','text','Delimiter','\t','TextType','string');
mappingData.bta.rxns = cellstr(original.kegg);
mappingData.bta.rxnNames = cellstr(fillmissing(original.name,'constant',""));
mappingData.bta.grRules = cellstr(fillmissing(original.gpr,'constant',""));
donorData = load(donorV3File, 'iCow');
templateData = load(reconTemplateFile, 'recon');

strictRaw = strictData.brownSwissHomologyStrict;
brownSwissKegg = keggData.brownSwissKegg;
historicalV3 = donorData.iCow;
reconTemplate = templateData.recon;

assert(numel(strictRaw.rxns) == 5630, ...
    'Unexpected strict Brown Swiss seed size: %d reactions', numel(strictRaw.rxns));
assert(numel(brownSwissKegg.rxns) == 2371, ...
    'Unexpected Brown Swiss KEGG model size: %d reactions', numel(brownSwissKegg.rxns));
assert(numel(mappingData.KEGGIDs) == 1092, ...
    'Historical direct mapping row count changed');
assert(numel(mappingData.KEGG2BeMapped) == 1444, ...
    'Historical retained-KEGG row count changed');

% getModelFromHomology retains several Recon-sized annotation arrays. Repair
% those arrays by matching the selected reaction/metabolite IDs back to the
% exact Recon template before any merge operation.
brownSwissV1 = repairSeedAnnotations(strictRaw, reconTemplate);
brownSwissV1 = normalizeForRaven(brownSwissV1);
brownSwissV1.id = 'BrownSwissV1_strict_homology';
brownSwissV1.name = 'Brown Swiss V1 strict reciprocal homology seed';

% Use RAVEN's current eccodes convention internally. A synchronized
% rxnECNumbers compatibility field is restored in each saved checkpoint.
workingModel = brownSwissV1;
workingModel.eccodes = workingModel.rxnECNumbers;
workingModel = rmfield(workingModel, 'rxnECNumbers');

%% Recover the exact historical KEGG -> BiGG mapping rows
directSourceRows = mappingData.KEGGIDs(:);
directTargetRows = cellstr(erase(string(mappingData.Kegg2BiggPresentUnique.id(:)), '_cho'));
assert(numel(directSourceRows) == numel(directTargetRows), ...
    'Direct KEGG source and BiGG target arrays are not aligned');

applicableDirectRows = ismember(directSourceRows, brownSwissKegg.rxns);
directSourceRows = directSourceRows(applicableDirectRows);
directTargetRows = directTargetRows(applicableDirectRows);
directFormulaRows = mappingData.all_formulasUnique(applicableDirectRows);

directTargets = unique(directTargetRows, 'stable');
nDirectTargets = numel(directTargets);
directSources = cell(nDirectTargets, 1);
directMappingRowCount = zeros(nDirectTargets, 1);
for i = 1:nDirectTargets
    rows = strcmp(directTargetRows, directTargets{i});
    sources = unique(directSourceRows(rows), 'stable');
    directSources{i} = strjoin(sources, ';');
    directMappingRowCount(i) = sum(rows);
end

% The sole repeated target is SELNPS, represented by two historical proton
% variants. The final historical V3 definition is used as the authority.
assert(nDirectTargets == 1089, ...
    'Expected 1,089 applicable unique BiGG targets, found %d', nDirectTargets);
assert(all(ismember(directTargets, historicalV3.rxns)), ...
    'One or more direct BiGG targets are absent from historical iCowV3');

targetAlreadyInSeed = ismember(directTargets, workingModel.rxns);
existingDirectTargets = directTargets(targetAlreadyInSeed);
existingDirectSources = directSources(targetAlreadyInSeed);
newDirectTargets = directTargets(~targetAlreadyInSeed);
newDirectSources = directSources(~targetAlreadyInSeed);

assert(numel(existingDirectTargets) == 64, ...
    'Expected 64 direct targets already in the Brown Swiss seed, found %d', ...
    numel(existingDirectTargets));
assert(numel(newDirectTargets) == 1025, ...
    'Expected 1,025 new direct targets, found %d', numel(newDirectTargets));

% Follow the original workflow: when a BiGG target already exists in the
% strict seed, retain its homology-derived definition/GPR. Record the KEGG
% support in annotations and the audit table rather than replacing it.
workingModel = annotateExistingKeggSupport(workingModel, ...
    existingDirectTargets, existingDirectSources);

[workingModel, directNewMetabolites] = addHistoricalMappedSet( ...
    workingModel, historicalV3, brownSwissKegg, ...
    newDirectTargets, newDirectSources, 'mapped_kegg_bigg_addition');

assert(numel(workingModel.rxns) == 6655, ...
    'Brown Swiss V2 reaction count should be 6,655, found %d', ...
    numel(workingModel.rxns));

brownSwissV2 = makeCompatibilityCopy(workingModel);
brownSwissV2.id = 'BrownSwissV2_mapped_KEGG_BiGG';
brownSwissV2.name = 'Brown Swiss V2 strict homology plus mapped KEGG/BiGG reactions';

%% Add historically retained KEGG reactions with compound mapping
applicableRetained = ismember(mappingData.KEGG2BeMapped, brownSwissKegg.rxns);
retainedKeggCandidates = mappingData.KEGG2BeMapped(applicableRetained);
assert(numel(retainedKeggCandidates) == 1425, ...
    'Expected 1,425 applicable retained KEGG reactions, found %d', ...
    numel(retainedKeggCandidates));
assert(numel(unique(retainedKeggCandidates)) == numel(retainedKeggCandidates), ...
    'Retained KEGG reaction list contains duplicate identifiers');
assert(all(ismember(retainedKeggCandidates, historicalV3.rxns)), ...
    'One or more retained KEGG reactions are absent from historical iCowV3');

% Historical compound mapping collapsed both galactose anomers in R10619
% to the same BiGG metabolite, leaving an empty reaction. It was ultimately
% removed from iCowV23. Carry that verified QC decision forward now instead
% of deliberately creating an invalid zero-stoichiometry reaction.
[~, retainedCandidateIdx] = ismember(retainedKeggCandidates, historicalV3.rxns);
emptyHistorical = sum(abs(historicalV3.S(:, retainedCandidateIdx)), 1)' == 0;
invalidCollapsedRxns = retainedKeggCandidates(emptyHistorical);
assert(isequal(invalidCollapsedRxns, {'R10619'}), ...
    'Unexpected empty historical mapped reaction set');
retainedKeggRxns = retainedKeggCandidates(~emptyHistorical);
assert(numel(retainedKeggRxns) == 1424, ...
    'Expected 1,424 valid retained KEGG reactions after R10619 QC');
assert(~any(ismember(retainedKeggRxns, workingModel.rxns)), ...
    'A retained KEGG reaction is already present before the V3 addition');

[workingModel, retainedNewMetabolites] = addHistoricalMappedSet( ...
    workingModel, historicalV3, brownSwissKegg, ...
    retainedKeggRxns, retainedKeggRxns, 'retained_kegg_compound_mapped_addition');

assert(numel(workingModel.rxns) == 8079, ...
    'Brown Swiss V3 reaction count should be 8,079, found %d', ...
    numel(workingModel.rxns));

brownSwissV3 = makeCompatibilityCopy(workingModel);
brownSwissV3.id = 'BrownSwissV3_merged_homology_KEGG';
brownSwissV3.name = ['Brown Swiss V3 merged strict homology and KEGG draft ' ...
    'with historical BiGG/ModelSEED compound mapping'];

%% Mapping coverage and audits
representedKeggSources = union(unique(splitJoinedSources(directSources)), ...
    unique(retainedKeggRxns));
historicallyNonGlycanSources = union(unique(splitJoinedSources(directSources)), ...
    unique(retainedKeggCandidates));
excludedGlycanRxns = setdiff(brownSwissKegg.rxns, historicallyNonGlycanSources, 'stable');
assert(numel(representedKeggSources) == 2150, ...
    'Expected 2,150 represented valid non-glycan KEGG source reactions');
assert(numel(excludedGlycanRxns) == 220, ...
    'Expected 220 glycan reactions excluded by the historical workflow');

directAudit = buildDirectAudit(brownSwissV1, brownSwissV2, historicalV3, ...
    brownSwissKegg, directTargets, directSources, directMappingRowCount);
writetable(directAudit, fullfile(resultDir, 'direct_kegg_bigg_mapping_audit.tsv'), ...
    'FileType', 'text', 'Delimiter', '\t');

retainedAudit = buildRetainedAudit(brownSwissV3, historicalV3, ...
    brownSwissKegg, retainedKeggRxns);
writetable(retainedAudit, fullfile(resultDir, 'retained_kegg_compound_mapping_audit.tsv'), ...
    'FileType', 'text', 'Delimiter', '\t');

excludedAudit = buildExcludedAudit(brownSwissKegg, excludedGlycanRxns);
writetable(excludedAudit, fullfile(resultDir, 'excluded_glycan_reactions.tsv'), ...
    'FileType', 'text', 'Delimiter', '\t');

invalidAudit = buildInvalidAudit(brownSwissKegg, invalidCollapsedRxns);
writetable(invalidAudit, fullfile(resultDir, 'excluded_invalid_collapsed_reactions.tsv'), ...
    'FileType', 'text', 'Delimiter', '\t');

oldOnlyKegg = setdiff(mappingData.bta.rxns, brownSwissKegg.rxns, 'stable');
oldOnlyAudit = buildOldOnlyAudit(mappingData.bta, oldOnlyKegg);
writetable(oldOnlyAudit, fullfile(resultDir, ...
    'historical_bos_taurus_kegg_reactions_absent_brown_swiss.tsv'), ...
    'FileType', 'text', 'Delimiter', '\t');

% Duplicates are diagnosed but intentionally not removed here. The original
% workflow performs duplicate cleanup only after exchange/transport addition.
duplicateAudit = buildDuplicateStoichAudit(brownSwissV3);
writetable(duplicateAudit, fullfile(resultDir, ...
    'duplicate_stoichiometry_diagnostic_v3.tsv'), ...
    'FileType', 'text', 'Delimiter', '\t');
duplicateGroupCount = height(duplicateAudit);
duplicateReactionCount = sum(duplicateAudit.reaction_count);

%% Validation
validation = runValidation(brownSwissV1, brownSwissV2, brownSwissV3, ...
    historicalV3, brownSwissKegg, newDirectTargets, newDirectSources, ...
    directSources, retainedKeggRxns, excludedGlycanRxns, ...
    invalidCollapsedRxns, directNewMetabolites, retainedNewMetabolites);
writetable(validation, fullfile(resultDir, 'merge_validation_report.tsv'), ...
    'FileType', 'text', 'Delimiter', '\t');
assert(all(validation.passed), 'One or more Brown Swiss merge validation checks failed');

% checkModelStruct reports inherited duplicate metabolite names as warnings;
% structural errors are covered by the explicit validation table above.
checkModelStruct(brownSwissV3, false, false);

%% Summaries and reproducibility metadata
model_version = {'BrownSwissV1'; 'BrownSwissV2'; 'BrownSwissV3'};
stage = {'strict reciprocal homology seed'; ...
    'mapped KEGG to BiGG additions'; ...
    'retained KEGG reactions with mapped compounds'};
reactions = [numel(brownSwissV1.rxns); numel(brownSwissV2.rxns); numel(brownSwissV3.rxns)];
metabolites = [numel(brownSwissV1.mets); numel(brownSwissV2.mets); numel(brownSwissV3.mets)];
genes = [numel(brownSwissV1.genes); numel(brownSwissV2.genes); numel(brownSwissV3.genes)];
reaction_delta = [0; reactions(2) - reactions(1); reactions(3) - reactions(2)];
metabolite_delta = [0; metabolites(2) - metabolites(1); metabolites(3) - metabolites(2)];
gene_delta = [0; genes(2) - genes(1); genes(3) - genes(2)];
versionSummary = table(model_version, stage, reactions, metabolites, genes, ...
    reaction_delta, metabolite_delta, gene_delta);
writetable(versionSummary, fullfile(resultDir, 'merge_version_summary.tsv'), ...
    'FileType', 'text', 'Delimiter', '\t');

metric = { ...
    'brown_swiss_kegg_source_reactions'; ...
    'direct_mapping_rows_applicable'; ...
    'direct_unique_bigg_targets'; ...
    'direct_targets_already_in_seed'; ...
    'direct_targets_added_v2'; ...
    'retained_kegg_reactions_added_v3'; ...
    'represented_valid_non_glycan_kegg_sources'; ...
    'excluded_glycan_kegg_sources'; ...
    'excluded_invalid_collapsed_reactions'; ...
    'historical_bta_kegg_reactions_absent_brown_swiss'; ...
    'duplicate_stoichiometry_groups_v3'; ...
    'reactions_in_duplicate_groups_v3'; ...
    'new_metabolites_v2'; ...
    'new_metabolites_v3'};
value = [ ...
    numel(brownSwissKegg.rxns); ...
    numel(directSourceRows); ...
    numel(directTargets); ...
    numel(existingDirectTargets); ...
    numel(newDirectTargets); ...
    numel(retainedKeggRxns); ...
    numel(representedKeggSources); ...
    numel(excludedGlycanRxns); ...
    numel(invalidCollapsedRxns); ...
    numel(oldOnlyKegg); ...
    duplicateGroupCount; ...
    duplicateReactionCount; ...
    numel(directNewMetabolites); ...
    numel(retainedNewMetabolites)];
mappingSummary = table(metric, value);
writetable(mappingSummary, fullfile(resultDir, 'mapping_summary.tsv'), ...
    'FileType', 'text', 'Delimiter', '\t');

mergeMetadata = struct();
mergeMetadata.created = datestr(now, 30);
mergeMetadata.matlabVersion = version('-release');
mergeMetadata.ravenCommit = gitCommit(ravenDir);
mergeMetadata.strictFile = strictFile;
mergeMetadata.strictFileSha256 = sha256File(strictFile);
mergeMetadata.keggFile = keggFile;
mergeMetadata.keggFileSha256 = sha256File(keggFile);
mergeMetadata.workspaceFile = workspaceFile;
mergeMetadata.workspaceFileSha256 = sha256File(workspaceFile);
mergeMetadata.historicalV3File = donorV3File;
mergeMetadata.historicalV3FileSha256 = sha256File(donorV3File);
mergeMetadata.reconTemplateFile = reconTemplateFile;
mergeMetadata.reconTemplateFileSha256 = sha256File(reconTemplateFile);
mergeMetadata.method = ['Historical Bos taurus iCowV1-to-V3 KEGG/BiGG and ' ...
    'compound mapping, filtered to Brown Swiss KEGG evidence; new GPRs and ' ...
    'bounds taken only from BrownSwiss_KEGG105.'];
mergeMetadata.compartmentPolicy = ['As in historical Step 2, newly added ' ...
    'metabolites are assigned to c at this stage; suffix-based compartment ' ...
    'assignment belongs to the subsequent exchange/transport curation stage.'];

save(fullfile(resultDir, 'BrownSwissV1_normalized_strict_homology.mat'), ...
    'brownSwissV1', 'mergeMetadata', '-v7.3');
save(fullfile(resultDir, 'BrownSwissV2_mapped_KEGG_BiGG.mat'), ...
    'brownSwissV2', 'mergeMetadata', '-v7.3');
save(fullfile(resultDir, 'BrownSwissV3_merged_homology_KEGG.mat'), ...
    'brownSwissV3', 'mergeMetadata', '-v7.3');
save(fullfile(resultDir, 'merge_validation.mat'), ...
    'validation', 'versionSummary', 'mappingSummary', 'mergeMetadata', '-v7');

fprintf('\nBrown Swiss KEGG/BiGG merge completed.\n');
fprintf('V1: %d reactions, %d metabolites, %d genes\n', ...
    reactions(1), metabolites(1), genes(1));
fprintf('V2: %d reactions, %d metabolites, %d genes\n', ...
    reactions(2), metabolites(2), genes(2));
fprintf('V3: %d reactions, %d metabolites, %d genes\n', ...
    reactions(3), metabolites(3), genes(3));
fprintf('Results: %s\n', resultDir);


function model = repairSeedAnnotations(model, template)
% Repair template-sized annotation arrays left by getModelFromHomology.
    [tfRxn, rxnIdx] = ismember(model.rxns, template.rxns);
    [tfMet, metIdx] = ismember(model.mets, template.mets);
    assert(all(tfRxn), 'A strict-model reaction is absent from the Recon template');
    assert(all(tfMet), 'A strict-model metabolite is absent from the Recon template');

    rxnFields = {'rxnECNumbers','rxnKEGGID','rxnCOG','rxnKeggOrthology', ...
        'rxnReconMap','rxnThermo','rxnDeltaGR','rxnDeltaGRerr', ...
        'rxnComp','rxnMapResult'};
    for i = 1:numel(rxnFields)
        field = rxnFields{i};
        if isfield(template, field)
            model.(field) = selectTemplateRows(template.(field), rxnIdx);
        end
    end

    metFields = {'metHMDBID','metInChIString','metKEGGID','metPubChemID', ...
        'metCHEBIID','metPdMap','metReconMap','metCompSymbol','metCharge', ...
        'metSEEDID','metDeltaGFstd','metDeltaGFerr','metDeltaGFtr', ...
        'metMass','struct_cues'};
    for i = 1:numel(metFields)
        field = metFields{i};
        if isfield(template, field)
            model.(field) = selectTemplateRows(template.(field), metIdx);
        end
    end
end


function selected = selectTemplateRows(values, indexes)
% Select rows safely when the template has a small number of trailing
% reactions without a particular annotation field.
    n = numel(indexes);
    nCols = size(values, 2);
    valid = indexes <= size(values, 1);
    if iscell(values)
        selected = cell(n, nCols);
    elseif isnumeric(values)
        selected = NaN(n, nCols);
    elseif islogical(values)
        selected = false(n, nCols);
    elseif isstring(values)
        selected = strings(n, nCols);
    else
        error('Unsupported template annotation class: %s', class(values));
    end
    selected(valid, :) = values(indexes(valid), :);
end


function model = normalizeForRaven(model)
    model.metCharges = double(model.metCharges);
    for i = 1:numel(model.subSystems)
        value = model.subSystems{i};
        if ischar(value)
            model.subSystems{i} = {value};
        elseif isstring(value)
            model.subSystems{i} = cellstr(value(:));
        elseif isempty(value)
            model.subSystems{i} = {''};
        elseif ~iscell(value)
            model.subSystems{i} = {char(string(value))};
        end
    end
end


function model = annotateExistingKeggSupport(model, targets, sources)
    for i = 1:numel(targets)
        rxnIdx = find(strcmp(model.rxns, targets{i}), 1);
        assert(~isempty(rxnIdx), 'Existing mapped target was not found: %s', targets{i});
        model.rxnKEGGID{rxnIdx} = appendDelimited(model.rxnKEGGID{rxnIdx}, sources{i});
        note = sprintf('Brown Swiss KEGG support: %s; strict homology definition and GPR retained.', sources{i});
        model.rxnNotes{rxnIdx} = appendDelimited(model.rxnNotes{rxnIdx}, note);
    end
end


function [model, newMetIds] = addHistoricalMappedSet(model, donor, keggModel, ...
    targetRxns, sourceKeggJoined, stageLabel)

    nRxns = numel(targetRxns);
    assert(nRxns == numel(sourceKeggJoined), 'Target/source mapping length mismatch');
    [tfDonor, donorRxnIdx] = ismember(targetRxns, donor.rxns);
    assert(all(tfDonor), 'A target reaction is absent from the historical V3 donor');

    % Add every required metabolite before adding reactions. Historical Step
    % 2 assigned new compounds to c; compartment suffix interpretation is
    % deliberately deferred to the subsequent curation stage.
    donorMetMask = any(donor.S(:, donorRxnIdx) ~= 0, 2);
    requiredMets = donor.mets(donorMetMask);
    newMetIds = setdiff(requiredMets, model.mets, 'stable');
    if ~isempty(newMetIds)
        [tfNewMet, donorMetIdx] = ismember(newMetIds, donor.mets);
        assert(all(tfNewMet), 'A required metabolite is absent from the donor model');
        oldMetCount = numel(model.mets);

        metsToAdd = struct();
        metsToAdd.mets = newMetIds;
        % IDs are used temporarily to avoid name-collision rejection; the
        % historical names are restored immediately after addition.
        metsToAdd.metNames = newMetIds;
        metsToAdd.compartments = repmat({'c'}, numel(newMetIds), 1);
        if isfield(donor, 'metFormulas')
            metsToAdd.metFormulas = donor.metFormulas(donorMetIdx);
        end
        if isfield(donor, 'metSmiles')
            metsToAdd.metSmiles = donor.metSmiles(donorMetIdx);
        end
        if isfield(donor, 'metCharges')
            metsToAdd.metCharges = double(donor.metCharges(donorMetIdx));
        end
        model = addMets(model, metsToAdd, false);
        model = padLegacyMetFields(model, oldMetCount, numel(newMetIds));
        model = copyHistoricalMetAnnotations(model, donor, newMetIds, donorMetIdx);
    end

    rxnsToAdd = struct();
    rxnsToAdd.rxns = targetRxns(:);
    rxnsToAdd.mets = cell(nRxns, 1);
    rxnsToAdd.stoichCoeffs = cell(nRxns, 1);
    rxnsToAdd.rxnNames = donor.rxnNames(donorRxnIdx);
    rxnsToAdd.lb = zeros(nRxns, 1);
    rxnsToAdd.ub = zeros(nRxns, 1);
    rxnsToAdd.c = zeros(nRxns, 1);
    rxnsToAdd.eccodes = cell(nRxns, 1);
    rxnsToAdd.subSystems = cell(nRxns, 1);
    rxnsToAdd.grRules = cell(nRxns, 1);
    rxnsToAdd.rxnNotes = cell(nRxns, 1);
    rxnsToAdd.rxnReferences = cell(nRxns, 1);
    rxnsToAdd.rxnConfidenceScores = NaN(nRxns, 1);
    rxnsToAdd.rxnFrom = repmat({stageLabel}, nRxns, 1);

    primarySources = cell(nRxns, 1);
    for i = 1:nRxns
        nz = find(donor.S(:, donorRxnIdx(i)) ~= 0);
        rxnsToAdd.mets{i} = donor.mets(nz);
        rxnsToAdd.stoichCoeffs{i} = full(donor.S(nz, donorRxnIdx(i)));

        sources = strsplit(sourceKeggJoined{i}, ';');
        sources = sources(~cellfun(@isempty, sources));
        assert(~isempty(sources), 'No KEGG source supplied for %s', targetRxns{i});
        primarySources{i} = sources{1};

        sourceRules = cell(numel(sources), 1);
        sourceEcs = cell(numel(sources), 1);
        sourceSubsystems = cell(numel(sources), 1);
        sourceLbs = zeros(numel(sources), 1);
        sourceUbs = zeros(numel(sources), 1);
        for j = 1:numel(sources)
            sourceIdx = find(strcmp(keggModel.rxns, sources{j}), 1);
            assert(~isempty(sourceIdx), 'Brown Swiss KEGG source is absent: %s', sources{j});
            sourceRules{j} = keggModel.grRules{sourceIdx};
            sourceEcs{j} = keggModel.eccodes{sourceIdx};
            sourceSubsystems{j} = keggModel.subSystems{sourceIdx};
            sourceLbs(j) = keggModel.lb(sourceIdx);
            sourceUbs(j) = keggModel.ub(sourceIdx);
        end
        assert(numel(unique(sourceLbs)) == 1 && numel(unique(sourceUbs)) == 1, ...
            'Conflicting Brown Swiss KEGG bounds map to target %s', targetRxns{i});
        rxnsToAdd.lb(i) = sourceLbs(1);
        rxnsToAdd.ub(i) = sourceUbs(1);
        rxnsToAdd.grRules{i} = joinRulesOr(sourceRules);
        rxnsToAdd.eccodes{i} = joinDelimitedUnique(sourceEcs, ';');
        rxnsToAdd.subSystems{i} = flattenSubsystems(sourceSubsystems);
        rxnsToAdd.rxnNotes{i} = sprintf(['Added at %s from Brown Swiss KEGG reaction(s) %s; ' ...
            'stoichiometry and compound identifiers follow the historical Bos taurus V3 mapping.'], ...
            stageLabel, sourceKeggJoined{i});
        rxnsToAdd.rxnReferences{i} = '';
    end

    oldRxnCount = numel(model.rxns);
    model = addRxns(model, rxnsToAdd, 1, [], false, true);
    model = padLegacyRxnFields(model, oldRxnCount, nRxns);

    newIdx = oldRxnCount + (1:nRxns);
    for i = 1:nRxns
        model.rxnKEGGID{newIdx(i)} = sourceKeggJoined{i};
    end
end


function model = padLegacyMetFields(model, oldCount, nAdd)
    fields = {'metHMDBID','metInChIString','metKEGGID','metPubChemID', ...
        'metCHEBIID','metPdMap','metReconMap','metCompSymbol','metCharge', ...
        'metSEEDID','metDeltaGFstd','metDeltaGFerr','metDeltaGFtr', ...
        'metMass','struct_cues'};
    for i = 1:numel(fields)
        field = fields{i};
        if isfield(model, field) && size(model.(field), 1) == oldCount
            model.(field) = appendEmptyRows(model.(field), nAdd);
        end
    end
end


function model = padLegacyRxnFields(model, oldCount, nAdd)
    fields = {'rxnKEGGID','rxnCOG','rxnKeggOrthology','rxnReconMap', ...
        'rxnThermo','rxnDeltaGR','rxnDeltaGRerr','rxnComp','rxnMapResult'};
    for i = 1:numel(fields)
        field = fields{i};
        if isfield(model, field) && size(model.(field), 1) == oldCount
            model.(field) = appendEmptyRows(model.(field), nAdd);
        end
    end
end


function values = appendEmptyRows(values, nAdd)
    nCols = size(values, 2);
    if iscell(values)
        filler = cell(nAdd, nCols);
    elseif isnumeric(values)
        filler = NaN(nAdd, nCols);
    elseif islogical(values)
        filler = false(nAdd, nCols);
    elseif isstring(values)
        filler = strings(nAdd, nCols);
    else
        error('Unsupported legacy field class: %s', class(values));
    end
    values = [values; filler];
end


function model = copyHistoricalMetAnnotations(model, donor, metIds, donorIdx)
    [tfModel, modelIdx] = ismember(metIds, model.mets);
    assert(all(tfModel), 'A newly added metabolite is absent after addMets');
    fields = {'metNames','metFormulas','metCharges','metSmiles','metHMDBID', ...
        'metInChIString','metKEGGID','metPubChemID','metCHEBIID','metPdMap', ...
        'metReconMap','metCharge','metSEEDID','metDeltaGFstd','metDeltaGFerr', ...
        'metDeltaGFtr','metMass','struct_cues'};
    for i = 1:numel(fields)
        field = fields{i};
        if isfield(model, field) && isfield(donor, field) ...
                && size(donor.(field), 1) == numel(donor.mets)
            model.(field)(modelIdx, :) = donor.(field)(donorIdx, :);
        end
    end
    if isfield(model, 'metCompSymbol')
        model.metCompSymbol(modelIdx) = repmat({'c'}, numel(modelIdx), 1);
    end
end


function model = makeCompatibilityCopy(model)
    model.rxnECNumbers = model.eccodes;
    model.metCharges = double(model.metCharges);
end


function audit = buildDirectAudit(v1, v2, donor, keggModel, ...
    targets, sources, mappingRows)
    n = numel(targets);
    source_kegg_rxn = sources(:);
    target_bigg_rxn = targets(:);
    mapping_row_count = mappingRows(:);
    target_status = cell(n, 1);
    source_gpr = cell(n, 1);
    seed_gpr = cell(n, 1);
    final_gpr = cell(n, 1);
    gpr_action = cell(n, 1);
    stoichiometry_matches_historical_v3 = false(n, 1);
    lower_bound = zeros(n, 1);
    upper_bound = zeros(n, 1);
    imported_historical_np_xp_gpr = false(n, 1);
    for i = 1:n
        sourceList = strsplit(sources{i}, ';');
        sourceRules = cell(numel(sourceList), 1);
        sourceLbs = zeros(numel(sourceList), 1);
        sourceUbs = zeros(numel(sourceList), 1);
        for j = 1:numel(sourceList)
            kidx = find(strcmp(keggModel.rxns, sourceList{j}), 1);
            sourceRules{j} = keggModel.grRules{kidx};
            sourceLbs(j) = keggModel.lb(kidx);
            sourceUbs(j) = keggModel.ub(kidx);
        end
        source_gpr{i} = joinRulesOr(sourceRules);
        lower_bound(i) = sourceLbs(1);
        upper_bound(i) = sourceUbs(1);

        v1idx = find(strcmp(v1.rxns, targets{i}), 1);
        v2idx = find(strcmp(v2.rxns, targets{i}), 1);
        didx = find(strcmp(donor.rxns, targets{i}), 1);
        if isempty(v1idx)
            target_status{i} = 'added_v2';
            seed_gpr{i} = '';
            gpr_action{i} = 'Brown_Swiss_KEGG_GPR_added';
        else
            target_status{i} = 'already_in_strict_seed';
            seed_gpr{i} = v1.grRules{v1idx};
            gpr_action{i} = 'strict_homology_GPR_retained';
        end
        final_gpr{i} = v2.grRules{v2idx};
        stoichiometry_matches_historical_v3(i) = reactionStoichEqual(v2, v2idx, donor, didx);
        imported_historical_np_xp_gpr(i) = contains(final_gpr{i}, 'NP_') ...
            || contains(final_gpr{i}, 'XP_');
    end
    audit = table(source_kegg_rxn, target_bigg_rxn, mapping_row_count, ...
        target_status, source_gpr, seed_gpr, final_gpr, gpr_action, ...
        stoichiometry_matches_historical_v3, lower_bound, upper_bound, ...
        imported_historical_np_xp_gpr);
end


function audit = buildRetainedAudit(v3, donor, keggModel, rxns)
    n = numel(rxns);
    source_kegg_rxn = rxns(:);
    target_rxn = rxns(:);
    compound_mapping_status = cell(n, 1);
    retained_kegg_compounds = cell(n, 1);
    source_gpr = cell(n, 1);
    final_gpr = cell(n, 1);
    stoichiometry_matches_historical_v3 = false(n, 1);
    lower_bound = zeros(n, 1);
    upper_bound = zeros(n, 1);
    imported_historical_np_xp_gpr = false(n, 1);
    for i = 1:n
        vidx = find(strcmp(v3.rxns, rxns{i}), 1);
        didx = find(strcmp(donor.rxns, rxns{i}), 1);
        kidx = find(strcmp(keggModel.rxns, rxns{i}), 1);
        metIds = donor.mets(donor.S(:, didx) ~= 0);
        isKeggCompound = ~cellfun(@isempty, regexp(metIds, '^C\d{5}_[A-Za-z]$', 'once'));
        remaining = unique(metIds(isKeggCompound), 'stable');
        if isempty(remaining)
            compound_mapping_status{i} = 'all_compounds_mapped_to_BiGG';
            retained_kegg_compounds{i} = '';
        else
            compound_mapping_status{i} = 'partial_mapping_KEGG_compounds_retained';
            retained_kegg_compounds{i} = strjoin(remaining, ';');
        end
        source_gpr{i} = keggModel.grRules{kidx};
        final_gpr{i} = v3.grRules{vidx};
        stoichiometry_matches_historical_v3(i) = reactionStoichEqual(v3, vidx, donor, didx);
        lower_bound(i) = keggModel.lb(kidx);
        upper_bound(i) = keggModel.ub(kidx);
        imported_historical_np_xp_gpr(i) = contains(final_gpr{i}, 'NP_') ...
            || contains(final_gpr{i}, 'XP_');
    end
    audit = table(source_kegg_rxn, target_rxn, compound_mapping_status, ...
        retained_kegg_compounds, source_gpr, final_gpr, ...
        stoichiometry_matches_historical_v3, lower_bound, upper_bound, ...
        imported_historical_np_xp_gpr);
end


function audit = buildExcludedAudit(keggModel, rxns)
    [tf, idx] = ismember(rxns, keggModel.rxns);
    assert(all(tf), 'An excluded reaction is absent from Brown Swiss KEGG');
    source_kegg_rxn = rxns(:);
    reaction_name = keggModel.rxnNames(idx);
    brown_swiss_gpr = keggModel.grRules(idx);
    exclusion_reason = repmat({'glycan reaction excluded by historical iCow V1-to-V3 workflow'}, ...
        numel(rxns), 1);
    audit = table(source_kegg_rxn, reaction_name, brown_swiss_gpr, exclusion_reason);
end


function audit = buildInvalidAudit(keggModel, rxns)
    [tf, idx] = ismember(rxns, keggModel.rxns);
    assert(all(tf), 'An invalid collapsed reaction is absent from Brown Swiss KEGG');
    source_kegg_rxn = rxns(:);
    reaction_name = keggModel.rxnNames(idx);
    brown_swiss_gpr = keggModel.grRules(idx);
    original_kegg_equation = repmat({'C00124 <=> C00984'}, numel(rxns), 1);
    mapping_problem = repmat({['C00124 and C00984 both mapped to the same BiGG galactose ' ...
        'metabolite, producing an empty stoichiometric column']}, numel(rxns), 1);
    action = repmat({['excluded now; this reproduces the verified iCowV23 QC removal ' ...
        'without carrying an invalid reaction through intermediate versions']}, numel(rxns), 1);
    audit = table(source_kegg_rxn, reaction_name, brown_swiss_gpr, ...
        original_kegg_equation, mapping_problem, action);
end


function audit = buildDuplicateStoichAudit(model)
% Group identical or direction-reversed stoichiometric columns. Bounds and
% biological meaning are not used, so this is a diagnostic for the later
% duplicate-curation stage rather than an automatic deletion list.
    nRxns = numel(model.rxns);
    keys = cell(nRxns, 1);
    for i = 1:nRxns
        nz = find(model.S(:, i) ~= 0);
        coeff = full(model.S(nz, i));
        if isempty(nz)
            keys{i} = 'EMPTY';
        else
            if coeff(1) < 0
                coeff = -coeff;
            end
            keys{i} = sprintf('%d:%.15g;', [nz'; coeff']);
        end
    end
    [uniqueKeys, ~, groupIndex] = unique(keys);
    counts = accumarray(groupIndex, 1);
    duplicateGroups = find(counts > 1 & ~strcmp(uniqueKeys, 'EMPTY'));

    group_id = cell(numel(duplicateGroups), 1);
    reaction_count = zeros(numel(duplicateGroups), 1);
    reaction_ids = cell(numel(duplicateGroups), 1);
    orientation = cell(numel(duplicateGroups), 1);
    for i = 1:numel(duplicateGroups)
        members = find(groupIndex == duplicateGroups(i));
        group_id{i} = sprintf('DUP%04d', i);
        reaction_count(i) = numel(members);
        reaction_ids{i} = strjoin(model.rxns(members), ';');
        reference = model.S(:, members(1));
        exact = true;
        for j = 2:numel(members)
            if ~isequal(reference, model.S(:, members(j)))
                exact = false;
                break;
            end
        end
        if exact
            orientation{i} = 'same_direction';
        else
            orientation{i} = 'same_or_reversed_direction';
        end
    end
    audit = table(group_id, reaction_count, reaction_ids, orientation);
end


function audit = buildOldOnlyAudit(oldKeggModel, rxns)
    [tf, idx] = ismember(rxns, oldKeggModel.rxns);
    assert(all(tf), 'An old-only KEGG reaction is absent from the old model');
    source_kegg_rxn = rxns(:);
    reaction_name = oldKeggModel.rxnNames(idx);
    historical_gpr = oldKeggModel.grRules(idx);
    status = repmat({'not supported in Brown Swiss KEGG105 run; not transferred'}, ...
        numel(rxns), 1);
    audit = table(source_kegg_rxn, reaction_name, historical_gpr, status);
end


function report = runValidation(v1, v2, v3, donor, keggModel, ...
    directRxns, directSources, allDirectSources, retainedRxns, ...
    excludedRxns, invalidRxns, directMets, retainedMets)

    checks = {};
    passed = [];
    details = {};
    [checks, passed, details] = addCheck(checks, passed, details, ...
        'V1_expected_counts', numel(v1.rxns) == 5630 && numel(v1.mets) == 4557, ...
        sprintf('%d reactions; %d metabolites', numel(v1.rxns), numel(v1.mets)));
    [checks, passed, details] = addCheck(checks, passed, details, ...
        'V2_expected_reactions', numel(v2.rxns) == 6655, sprintf('%d', numel(v2.rxns)));
    [checks, passed, details] = addCheck(checks, passed, details, ...
        'V3_expected_reactions', numel(v3.rxns) == 8079, sprintf('%d', numel(v3.rxns)));
    [checks, passed, details] = addCheck(checks, passed, details, ...
        'V3_S_dimensions', isequal(size(v3.S), [numel(v3.mets), numel(v3.rxns)]), ...
        sprintf('%d x %d', size(v3.S,1), size(v3.S,2)));
    [checks, passed, details] = addCheck(checks, passed, details, ...
        'V3_rxnGeneMat_dimensions', ...
        isequal(size(v3.rxnGeneMat), [numel(v3.rxns), numel(v3.genes)]), ...
        sprintf('%d x %d', size(v3.rxnGeneMat,1), size(v3.rxnGeneMat,2)));
    uniqueIds = numel(unique(v3.rxns)) == numel(v3.rxns) ...
        && numel(unique(v3.mets)) == numel(v3.mets) ...
        && numel(unique(v3.genes)) == numel(v3.genes);
    [checks, passed, details] = addCheck(checks, passed, details, ...
        'V3_unique_identifiers', uniqueIds, 'reactions, metabolites and genes');

    seedUnchanged = isequal(v1.rxns, v3.rxns(1:numel(v1.rxns))) ...
        && isequal(v1.mets, v3.mets(1:numel(v1.mets))) ...
        && isequal(v1.S, v3.S(1:numel(v1.mets), 1:numel(v1.rxns))) ...
        && isequal(v1.lb, v3.lb(1:numel(v1.rxns))) ...
        && isequal(v1.ub, v3.ub(1:numel(v1.rxns))) ...
        && isequal(v1.grRules, v3.grRules(1:numel(v1.rxns)));
    [checks, passed, details] = addCheck(checks, passed, details, ...
        'strict_seed_core_unchanged', seedUnchanged, ...
        'reaction IDs, metabolite IDs, S, bounds and GPRs');

    directStoich = allReactionStoichMatches(v3, donor, directRxns);
    retainedStoich = allReactionStoichMatches(v3, donor, retainedRxns);
    [checks, passed, details] = addCheck(checks, passed, details, ...
        'direct_added_stoichiometry_matches_historical_V3', directStoich, ...
        sprintf('%d reactions', numel(directRxns)));
    [checks, passed, details] = addCheck(checks, passed, details, ...
        'retained_added_stoichiometry_matches_historical_V3', retainedStoich, ...
        sprintf('%d reactions', numel(retainedRxns)));

    addedRxns = [directRxns; retainedRxns];
    [~, addedIdx] = ismember(addedRxns, v3.rxns);
    addedRules = v3.grRules(addedIdx);
    cleanAddedRules = all(startsWith(extractAllGenes(addedRules), 'egapxtmp_'));
    [checks, passed, details] = addCheck(checks, passed, details, ...
        'new_GPRs_use_only_Brown_Swiss_loci', cleanAddedRules, ...
        sprintf('%d newly added reactions', numel(addedRxns)));
    noOldImported = ~any(contains(addedRules, 'NP_') | contains(addedRules, 'XP_') ...
        | contains(addedRules, 'OLD_hsa_'));
    [checks, passed, details] = addCheck(checks, passed, details, ...
        'no_historical_NP_XP_GPR_imported', noOldImported, ...
        'newly added GPR strings');

    nonGlycanCoverage = numel(unique([splitJoinedSources(allDirectSources); retainedRxns])) == 2150;
    [checks, passed, details] = addCheck(checks, passed, details, ...
        'all_valid_non_glycan_Brown_Swiss_KEGG_sources_represented', nonGlycanCoverage, ...
        '2,150/2,150 after excluding invalid R10619');
    [checks, passed, details] = addCheck(checks, passed, details, ...
        'historical_glycan_exclusion_reproduced', numel(excludedRxns) == 220, ...
        sprintf('%d excluded glycan reactions', numel(excludedRxns)));
    [checks, passed, details] = addCheck(checks, passed, details, ...
        'known_empty_R10619_excluded_early', isequal(invalidRxns, {'R10619'}) ...
        && ~ismember('R10619', v3.rxns), ...
        'C00124 and C00984 collapse to the same BiGG galactose metabolite');

    allNewMets = unique([directMets; retainedMets], 'stable');
    [~, newMetIdx] = ismember(allNewMets, v3.mets);
    cIdx = find(strcmp(v3.comps, 'c'), 1);
    stage2CompartmentPolicy = all(v3.metComps(newMetIdx) == cIdx);
    [checks, passed, details] = addCheck(checks, passed, details, ...
        'historical_stage2_compartment_policy', stage2CompartmentPolicy, ...
        sprintf('%d new metabolites assigned to c pending Step 3 suffix curation', numel(allNewMets)));

    annotationLengths = numel(v3.rxnECNumbers) == numel(v3.rxns) ...
        && numel(v3.rxnKEGGID) == numel(v3.rxns) ...
        && numel(v3.metKEGGID) == numel(v3.mets) ...
        && numel(v3.metCompSymbol) == numel(v3.mets);
    [checks, passed, details] = addCheck(checks, passed, details, ...
        'annotation_array_dimensions_repaired', annotationLengths, ...
        'rxnECNumbers, rxnKEGGID, metKEGGID and metCompSymbol');

    boundsMatch = addedBoundsMatch(v3, keggModel, directRxns, directSources) ...
        && addedBoundsMatch(v3, keggModel, retainedRxns, retainedRxns);
    [checks, passed, details] = addCheck(checks, passed, details, ...
        'added_bounds_match_Brown_Swiss_KEGG', boundsMatch, ...
        sprintf('%d reactions', numel(addedRxns)));

    report = table(checks, logical(passed), details, ...
        'VariableNames', {'check','passed','details'});
end


function tf = addedBoundsMatch(model, keggModel, targets, sourceJoined)
    tf = true;
    for i = 1:numel(targets)
        midx = find(strcmp(model.rxns, targets{i}), 1);
        sources = strsplit(sourceJoined{i}, ';');
        kidx = find(strcmp(keggModel.rxns, sources{1}), 1);
        if model.lb(midx) ~= keggModel.lb(kidx) || model.ub(midx) ~= keggModel.ub(kidx)
            tf = false;
            return;
        end
    end
end


function tf = allReactionStoichMatches(model, donor, rxns)
    tf = true;
    for i = 1:numel(rxns)
        midx = find(strcmp(model.rxns, rxns{i}), 1);
        didx = find(strcmp(donor.rxns, rxns{i}), 1);
        if isempty(midx) || isempty(didx) || ~reactionStoichEqual(model, midx, donor, didx)
            tf = false;
            return;
        end
    end
end


function tf = reactionStoichEqual(modelA, idxA, modelB, idxB)
    nzA = find(modelA.S(:, idxA) ~= 0);
    nzB = find(modelB.S(:, idxB) ~= 0);
    metsA = modelA.mets(nzA);
    metsB = modelB.mets(nzB);
    coeffA = full(modelA.S(nzA, idxA));
    coeffB = full(modelB.S(nzB, idxB));
    [metsA, orderA] = sort(metsA);
    [metsB, orderB] = sort(metsB);
    coeffA = coeffA(orderA);
    coeffB = coeffB(orderB);
    tf = isequal(metsA, metsB) && isequal(coeffA, coeffB);
end


function genes = extractAllGenes(rules)
    genes = {};
    for i = 1:numel(rules)
        matches = regexp(rules{i}, '(?:egapxtmp_\d+|OLD_hsa_NP_\d+\.\d+|NP_\d+\.\d+|XP_\d+\.\d+)', 'match');
        genes = [genes; matches(:)]; %#ok<AGROW>
    end
    genes = unique(genes);
end


function values = splitJoinedSources(joined)
    values = {};
    for i = 1:numel(joined)
        parts = strsplit(joined{i}, ';');
        values = [values; parts(:)]; %#ok<AGROW>
    end
    values = values(~cellfun(@isempty, values));
end


function rule = joinRulesOr(rules)
    rules = rules(~cellfun(@isempty, rules));
    rules = unique(rules, 'stable');
    if isempty(rules)
        rule = '';
    elseif numel(rules) == 1
        rule = rules{1};
    else
        wrapped = cellfun(@(x) ['(' x ')'], rules, 'UniformOutput', false);
        rule = strjoin(wrapped, ' or ');
    end
end


function value = flattenSubsystems(subsystems)
    values = {};
    for i = 1:numel(subsystems)
        current = subsystems{i};
        if ischar(current)
            values{end+1,1} = current; %#ok<AGROW>
        elseif isstring(current)
            values = [values; cellstr(current(:))]; %#ok<AGROW>
        elseif iscell(current)
            for j = 1:numel(current)
                values{end+1,1} = char(string(current{j})); %#ok<AGROW>
            end
        end
    end
    values = unique(values(~cellfun(@isempty, values)), 'stable');
    if isempty(values)
        value = {''};
    else
        value = values;
    end
end


function value = joinDelimitedUnique(values, delimiter)
    flattened = {};
    for i = 1:numel(values)
        current = values{i};
        if iscell(current)
            current = strjoin(cellfun(@char, current, 'UniformOutput', false), delimiter);
        else
            current = char(string(current));
        end
        parts = strsplit(current, delimiter);
        flattened = [flattened; parts(:)]; %#ok<AGROW>
    end
    flattened = strtrim(flattened);
    flattened = unique(flattened(~cellfun(@isempty, flattened)), 'stable');
    value = strjoin(flattened, delimiter);
end


function value = appendDelimited(existing, addition)
    if iscell(existing)
        existing = strjoin(cellfun(@char, existing, 'UniformOutput', false), '; ');
    elseif isstring(existing)
        existing = char(existing);
    elseif isempty(existing)
        existing = '';
    end
    if isempty(existing)
        value = addition;
    elseif contains(existing, addition)
        value = existing;
    else
        value = [existing '; ' addition];
    end
end


function [names, passed, details] = addCheck(names, passed, details, name, condition, detail)
    names{end+1,1} = name;
    passed(end+1,1) = logical(condition);
    details{end+1,1} = detail;
end


function digest = sha256File(path)
    [status, output] = system(sprintf('sha256sum "%s"', path));
    assert(status == 0, 'sha256sum failed for %s', path);
    parts = strsplit(strtrim(output));
    digest = parts{1};
end


function commit = gitCommit(path)
    [status, output] = system(sprintf('git -C "%s" rev-parse HEAD', path));
    if status == 0
        commit = strtrim(output);
    else
        commit = 'unknown';
    end
end

%% Brown Swiss draft reconstruction by bidirectional RAVEN homology
% Reproduces the original iCow strategy while explicitly repairing the
% historical Recon3D gene/grRule identifier mismatch before model transfer.

clearvars;

scriptDir = fileparts(mfilename('fullpath'));
baseDir = fileparts(scriptDir);
inputDir = fullfile(baseDir, 'inputs');
resultDir = fullfile(baseDir, 'results');

ravenDir = getenv('RAVEN_ROOT');
swissFasta = fullfile(inputDir, 'brown_swiss_representative_proteins.faa');
humanFasta = fullfile(inputDir, 'recon3d_human_reference.faa');
reconFile = fullfile(inputDir, 'reconLociUpdated.mat');
blastFile = fullfile(resultDir, 'brown_swiss_recon3d_bidirectional_blast.mat');

assert(isfile(swissFasta), 'Missing Brown Swiss FASTA: %s', swissFasta);
assert(isfile(humanFasta), 'Missing human template FASTA: %s', humanFasta);
assert(isfile(reconFile), 'Missing Recon3D template: %s', reconFile);
assert(isfolder(ravenDir), 'RAVEN was not found: %s', ravenDir);
if ~isfolder(resultDir)
    mkdir(resultDir);
end

addpath(genpath(ravenDir));

loaded = load(reconFile, 'recon');
recon = loaded.recon;

% The archived model stores numeric identifiers in recon.genes, while its
% GPR strings contain the RefSeq NP_ accessions used by Human.faa. Rebuild
% recon.genes explicitly from the GPRs before RAVEN validates the model.
templateGenes = {};
for i = 1:numel(recon.grRules)
    matches = regexp(recon.grRules{i}, 'NP_[0-9]+\.[0-9]+', 'match');
    templateGenes = [templateGenes; matches(:)]; %#ok<AGROW>
end
templateGenes = unique(templateGenes, 'stable');
assert(numel(templateGenes) >= 1800, ...
    'Unexpectedly few RefSeq proteins extracted from Recon3D GPRs: %d', numel(templateGenes));

recon.genes = templateGenes(:);
if isfield(recon, 'rules')
    recon = rmfield(recon, 'rules');
end
[recon.grRules, recon.rxnGeneMat, ruleIndexesToCheck] = standardizeGrRules(recon, false);
recon.id = 'hsa';

humanIds = readFastaIds(humanFasta);
swissIds = readFastaIds(swissFasta);
missingTemplateGenes = setdiff(templateGenes, humanIds);
assert(isempty(missingTemplateGenes), ...
    'Human reference FASTA is missing %d Recon3D GPR proteins', numel(missingTemplateGenes));
assert(numel(unique(swissIds)) == 19938, ...
    'Expected 19,938 unique Brown Swiss protein-coding loci, found %d', numel(unique(swissIds)));

[gitStatus, ravenCommit] = system(sprintf('git -C "%s" rev-parse HEAD', ravenDir));
if gitStatus ~= 0
    ravenCommit = 'unknown';
end
ravenCommit = strtrim(ravenCommit);

blastProvenance = struct();
blastProvenance.created = datestr(now, 30);
blastProvenance.matlabVersion = version;
blastProvenance.ravenCommit = ravenCommit;
blastProvenance.swissFasta = swissFasta;
blastProvenance.swissFastaSha256 = sha256File(swissFasta);
blastProvenance.humanFasta = humanFasta;
blastProvenance.humanFastaSha256 = sha256File(humanFasta);
blastProvenance.reconFile = reconFile;
blastProvenance.reconFileSha256 = sha256File(reconFile);
blastProvenance.nSwissGenes = numel(unique(swissIds));
blastProvenance.nHumanTemplateProteins = numel(templateGenes);
blastProvenance.nRuleIndexesToCheck = numel(ruleIndexesToCheck);
blastProvenance.getBlastEvalueCeiling = 1e-4; % RAVEN command uses "-evalue 10e-5".

if isfile(blastFile)
    savedBlast = load(blastFile, 'blastStructure', 'blastProvenance');
    assert(strcmp(savedBlast.blastProvenance.swissFastaSha256, blastProvenance.swissFastaSha256), ...
        'Existing BLAST result was generated from a different Swiss FASTA');
    assert(strcmp(savedBlast.blastProvenance.humanFastaSha256, blastProvenance.humanFastaSha256), ...
        'Existing BLAST result was generated from a different human FASTA');
    blastStructure = savedBlast.blastStructure;
    fprintf('Reusing verified bidirectional BLAST result: %s\n', blastFile);
else
    fprintf('Starting bidirectional RAVEN BLAST: hsa <-> BrownSwiss\n');
    [blastStructure, ~] = getBlast('BrownSwiss', swissFasta, 'hsa', humanFasta, false, false);
    blastProvenance.completed = datestr(now, 30);
    blastProvenance.direction1Hits = numel(blastStructure(1).evalue);
    blastProvenance.direction2Hits = numel(blastStructure(2).evalue);
    save(blastFile, 'blastStructure', 'blastProvenance', '-v7.3');
end

parameters = struct();
parameters.maxE = 1e-30;
parameters.minAlignmentLength = 200;
parameters.minPercentIdentity = 40;
parameters.onlyGenesInModels = false;
parameters.mapNewGenesToOld = true;

allModelFile = fullfile(resultDir, 'BrownSwiss_Recon3D_homology_all_bidirectional.mat');
if isfile(allModelFile)
    savedAll = load(allModelFile, 'brownSwissHomologyAll', 'hitGenesAll', 'blastProvenance');
    assert(strcmp(savedAll.blastProvenance.swissFastaSha256, blastProvenance.swissFastaSha256), ...
        'Existing all-bidirectional model used a different Swiss FASTA');
    assert(strcmp(savedAll.blastProvenance.humanFastaSha256, blastProvenance.humanFastaSha256), ...
        'Existing all-bidirectional model used a different human FASTA');
    brownSwissHomologyAll = savedAll.brownSwissHomologyAll;
    hitGenesAll = savedAll.hitGenesAll;
    fprintf('Reusing verified all-bidirectional model: %s\n', allModelFile);
else
    fprintf('Building all acceptable bidirectional-pair model (strictness 1) ...\n');
    [brownSwissHomologyAll, hitGenesAll] = getModelFromHomology( ...
        recon, blastStructure, 'BrownSwiss', {}, 1, ...
        parameters.onlyGenesInModels, parameters.maxE, ...
        parameters.minAlignmentLength, parameters.minPercentIdentity, ...
        parameters.mapNewGenesToOld);
    brownSwissHomologyAll.id = 'BrownSwiss_homology_all_bidirectional';
    save(allModelFile, 'brownSwissHomologyAll', 'hitGenesAll', ...
        'parameters', 'blastProvenance', '-v7.3');
end

strictModelFile = fullfile(resultDir, 'BrownSwiss_Recon3D_homology_best_reciprocal.mat');
if isfile(strictModelFile)
    savedStrict = load(strictModelFile, 'brownSwissHomologyStrict', 'hitGenesStrict', 'blastProvenance');
    assert(strcmp(savedStrict.blastProvenance.swissFastaSha256, blastProvenance.swissFastaSha256), ...
        'Existing strict model used a different Swiss FASTA');
    assert(strcmp(savedStrict.blastProvenance.humanFastaSha256, blastProvenance.humanFastaSha256), ...
        'Existing strict model used a different human FASTA');
    brownSwissHomologyStrict = savedStrict.brownSwissHomologyStrict;
    hitGenesStrict = savedStrict.hitGenesStrict;
    fprintf('Reusing verified best-reciprocal model: %s\n', strictModelFile);
else
    fprintf('Building best reciprocal-hit model (strictness 3) ...\n');
    [brownSwissHomologyStrict, hitGenesStrict] = getModelFromHomology( ...
        recon, blastStructure, 'BrownSwiss', {}, 3, ...
        parameters.onlyGenesInModels, parameters.maxE, ...
        parameters.minAlignmentLength, parameters.minPercentIdentity, ...
        parameters.mapNewGenesToOld);
    brownSwissHomologyStrict.id = 'BrownSwiss_homology_best_reciprocal';
    save(strictModelFile, 'brownSwissHomologyStrict', 'hitGenesStrict', ...
        'parameters', 'blastProvenance', '-v7.3');
end

summaryFile = fullfile(resultDir, 'homology_model_summary.tsv');
fid = fopen(summaryFile, 'w');
assert(fid ~= -1, 'Could not write %s', summaryFile);
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, 'model\tstrictness\treactions\tmetabolites\tgenes\tgene_supported_reactions\told_template_genes\tnew_swiss_genes\n');
oldGenesAll = [hitGenesAll.oldGenes{:}];
oldGenesStrict = [hitGenesStrict.oldGenes{:}];
fprintf(fid, 'all_bidirectional\t1\t%d\t%d\t%d\t%d\t%d\t%d\n', ...
    numel(brownSwissHomologyAll.rxns), numel(brownSwissHomologyAll.mets), ...
    numel(brownSwissHomologyAll.genes), nnz(any(brownSwissHomologyAll.rxnGeneMat, 2)), ...
    numel(unique(oldGenesAll)), sum(startsWith(brownSwissHomologyAll.genes, 'egapxtmp_')));
fprintf(fid, 'best_reciprocal\t3\t%d\t%d\t%d\t%d\t%d\t%d\n', ...
    numel(brownSwissHomologyStrict.rxns), numel(brownSwissHomologyStrict.mets), ...
    numel(brownSwissHomologyStrict.genes), nnz(any(brownSwissHomologyStrict.rxnGeneMat, 2)), ...
    numel(unique(oldGenesStrict)), sum(startsWith(brownSwissHomologyStrict.genes, 'egapxtmp_')));
clear cleanup;

save(fullfile(resultDir, 'homology_run_metadata.mat'), ...
    'parameters', 'blastProvenance', 'templateGenes', 'ruleIndexesToCheck', '-v7');

validate_homology_outputs(baseDir);

fprintf('Brown Swiss homology reconstruction completed.\n');
fprintf('Summary: %s\n', summaryFile);


function ids = readFastaIds(path)
fid = fopen(path, 'r');
assert(fid ~= -1, 'Could not open FASTA: %s', path);
cleanup = onCleanup(@() fclose(fid));
lines = textscan(fid, '%s', 'Delimiter', '\n', 'Whitespace', '');
lines = lines{1};
headers = lines(startsWith(lines, '>'));
ids = regexprep(headers, '^>([^ ]+).*$','$1');
ids = ids(:);
end


function digest = sha256File(path)
[status, output] = system(sprintf('sha256sum "%s"', path));
assert(status == 0, 'sha256sum failed for %s', path);
parts = strsplit(strtrim(output));
digest = parts{1};
end

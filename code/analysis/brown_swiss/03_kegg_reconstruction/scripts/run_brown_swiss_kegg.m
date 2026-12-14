%% Brown Swiss KEGG105 draft reconstruction with RAVEN
% Reproduces the positional getKEGGModelForOrganism call used for the
% original Bos taurus draft, changing only the target protein FASTA and
% keeping all HMM outputs isolated in the Brown Swiss results directory.

clearvars;

scriptDir = fileparts(mfilename('fullpath'));
baseDir = fileparts(scriptDir);
resultDir = fullfile(baseDir, 'results');
outDir = fullfile(resultDir, 'kegg_hmm_output');

ravenDir = getenv('RAVEN_ROOT');
swissFasta = fullfile(fileparts(baseDir), '02_draft_reconstruction', 'inputs', 'brown_swiss_representative_proteins.faa');
keggDataDir = getenv('KEGG105_HMM_ROOT');
keggModelFile = fullfile(ravenDir, 'external', 'kegg', 'keggModel.mat');
finalModelFile = fullfile(resultDir, 'BrownSwiss_KEGG105_GEM.mat');

assert(isfile(swissFasta), 'Missing Brown Swiss FASTA: %s', swissFasta);
assert(isfolder(keggDataDir), 'Missing KEGG HMM library: %s', keggDataDir);
assert(isfile(keggModelFile), 'Missing RAVEN KEGG model: %s', keggModelFile);
if ~isfolder(resultDir)
    mkdir(resultDir);
end
if ~isfolder(outDir)
    mkdir(outDir);
end

addpath(genpath(ravenDir));

swissIds = readFastaIds(swissFasta);
assert(numel(swissIds) == 19938, ...
    'Expected 19,938 Brown Swiss protein representatives, found %d', numel(swissIds));
assert(numel(unique(swissIds)) == numel(swissIds), ...
    'Brown Swiss FASTA contains duplicate identifiers');
assert(all(startsWith(swissIds, 'egapxtmp_')), ...
    'Brown Swiss FASTA identifiers are not stable EGAPx locus tags');

hmmFiles = dir(fullfile(keggDataDir, 'hmms', '*.hmm'));
assert(numel(hmmFiles) == 5738, ...
    'Expected 5,738 KEGG105 HMM files, found %d', numel(hmmFiles));

parameters = struct();
parameters.organismID = 'bta';
parameters.keepSpontaneous = false;
parameters.keepUndefinedStoich = false;
parameters.keepIncomplete = false;
parameters.keepGeneral = false;
parameters.cutOff = 1e-50;
% These values deliberately reproduce the original positional call.
parameters.minScoreRatioKO = 0.8;
parameters.minScoreRatioG = 0.3;
parameters.maxPhylDist = -1;
parameters.nSequences = inf;
parameters.seqIdentity = 1;

runMetadata = struct();
runMetadata.started = datestr(now, 30);
runMetadata.matlabVersion = version;
runMetadata.swissFasta = swissFasta;
runMetadata.swissFastaSha256 = sha256File(swissFasta);
runMetadata.keggDataDir = keggDataDir;
runMetadata.keggHmmCount = numel(hmmFiles);
runMetadata.keggModelFile = keggModelFile;
runMetadata.keggModelSha256 = sha256File(keggModelFile);
[gitStatus, ravenCommit] = system(sprintf('git -C "%s" rev-parse HEAD', ravenDir));
if gitStatus ~= 0
    ravenCommit = 'unknown';
end
runMetadata.ravenCommit = strtrim(ravenCommit);
runMetadata.parameters = parameters;

if isfile(finalModelFile)
    saved = load(finalModelFile, 'brownSwissKegg', 'runMetadata');
    assert(strcmp(saved.runMetadata.swissFastaSha256, runMetadata.swissFastaSha256), ...
        'Existing KEGG model used a different Brown Swiss FASTA');
    assert(strcmp(saved.runMetadata.keggModelSha256, runMetadata.keggModelSha256), ...
        'Existing KEGG model used a different RAVEN KEGG database model');
    brownSwissKegg = saved.brownSwissKegg;
    runMetadata = saved.runMetadata;
    fprintf('Reusing verified Brown Swiss KEGG model: %s\n', finalModelFile);
else
    fprintf('Starting Brown Swiss getKEGGModelForOrganism run.\n');
    fprintf('HMM library: %s\n', keggDataDir);
    fprintf('Isolated output: %s\n', outDir);

    % Exact historical positional call:
    % getKEGGModelForOrganism('bta', fasta, data, out, false, false,
    % false, false, 1e-50, 0.8, 0.3, -1, inf, 1)
    brownSwissKegg = getKEGGModelForOrganism( ...
        parameters.organismID, swissFasta, keggDataDir, outDir, ...
        parameters.keepSpontaneous, parameters.keepUndefinedStoich, ...
        parameters.keepIncomplete, parameters.keepGeneral, ...
        parameters.cutOff, parameters.minScoreRatioKO, ...
        parameters.minScoreRatioG, parameters.maxPhylDist, ...
        parameters.nSequences, parameters.seqIdentity);

    brownSwissKegg.id = 'BrownSwiss_KEGG105';
    brownSwissKegg.name = 'Brown Swiss KEGG105 homology draft';
    runMetadata.completed = datestr(now, 30);
    save(finalModelFile, 'brownSwissKegg', 'runMetadata', '-v7.3');
end

summaryFile = fullfile(resultDir, 'kegg_model_summary.tsv');
fid = fopen(summaryFile, 'w');
assert(fid ~= -1, 'Could not write %s', summaryFile);
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, 'model\treactions\tmetabolites\tgenes\tcompartments\tgene_supported_reactions\n');
fprintf(fid, 'BrownSwiss_KEGG105\t%d\t%d\t%d\t%d\t%d\n', ...
    numel(brownSwissKegg.rxns), numel(brownSwissKegg.mets), ...
    numel(brownSwissKegg.genes), numel(brownSwissKegg.comps), ...
    nnz(any(brownSwissKegg.rxnGeneMat, 2)));
clear cleanup;

validationReport = validateKeggOutput(brownSwissKegg, outDir, numel(hmmFiles));
save(fullfile(resultDir, 'kegg_validation.mat'), 'validationReport', '-v7');
writeValidationReport(fullfile(resultDir, 'kegg_validation_report.tsv'), validationReport);
assert(validationReport.allChecksPassed, ...
    'One or more Brown Swiss KEGG validation checks failed');

fprintf('Brown Swiss KEGG reconstruction completed.\n');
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


function report = validateKeggOutput(model, outDir, expectedHmmFiles)
names = {};
passed = [];
details = {};
[names, passed, details] = addCheck(names, passed, details, ...
    'S_dimensions', isequal(size(model.S), [numel(model.mets), numel(model.rxns)]), ...
    sprintf('%d x %d', size(model.S, 1), size(model.S, 2)));
[names, passed, details] = addCheck(names, passed, details, ...
    'rxnGeneMat_dimensions', ...
    isequal(size(model.rxnGeneMat), [numel(model.rxns), numel(model.genes)]), ...
    sprintf('%d x %d', size(model.rxnGeneMat, 1), size(model.rxnGeneMat, 2)));
[names, passed, details] = addCheck(names, passed, details, ...
    'unique_identifiers', ...
    numel(unique(model.rxns)) == numel(model.rxns) ...
    && numel(unique(model.mets)) == numel(model.mets) ...
    && numel(unique(model.genes)) == numel(model.genes), ...
    'reaction, metabolite and gene identifiers');
[names, passed, details] = addCheck(names, passed, details, ...
    'no_nan_numeric_core', ...
    ~any(isnan(nonzeros(model.S))) && ~any(isnan(model.b)) ...
    && ~any(isnan(model.c)) && ~any(isnan(model.lb)) && ~any(isnan(model.ub)), ...
    'S, b, c, lb and ub');
[names, passed, details] = addCheck(names, passed, details, ...
    'all_reactions_gene_supported', ...
    nnz(any(model.rxnGeneMat, 2)) == numel(model.rxns), ...
    sprintf('%d/%d', nnz(any(model.rxnGeneMat, 2)), numel(model.rxns)));
[names, passed, details] = addCheck(names, passed, details, ...
    'Brown_Swiss_gene_namespace', all(startsWith(model.genes, 'egapxtmp_')), ...
    'all model genes use stable EGAPx locus tags');
outputFiles = dir(fullfile(outDir, '*.out'));
[names, passed, details] = addCheck(names, passed, details, ...
    'all_HMM_outputs_present', numel(outputFiles) == expectedHmmFiles, ...
    sprintf('%d/%d', numel(outputFiles), expectedHmmFiles));

report = struct();
report.created = datestr(now, 30);
report.checkNames = names;
report.passed = passed;
report.details = details;
report.allChecksPassed = all(passed);
report.reactions = numel(model.rxns);
report.metabolites = numel(model.mets);
report.genes = numel(model.genes);
report.compartments = numel(model.comps);
report.geneSupportedReactions = nnz(any(model.rxnGeneMat, 2));
report.hmmOutputFiles = numel(outputFiles);
end


function [names, passed, details] = addCheck(names, passed, details, name, condition, detail)
names{end + 1, 1} = name;
passed(end + 1, 1) = logical(condition);
details{end + 1, 1} = detail;
end


function writeValidationReport(path, report)
fid = fopen(path, 'w');
assert(fid ~= -1, 'Could not write %s', path);
cleanup = onCleanup(@() fclose(fid));
fprintf(fid, 'check\tpassed\tdetails\n');
for i = 1:numel(report.checkNames)
    fprintf(fid, '%s\t%d\t%s\n', ...
        report.checkNames{i}, report.passed(i), report.details{i});
end
clear cleanup;
end

% Step 1: Import the mapping data from Excel
% Assuming your Excel file is saved as 'gene_mapping.xlsx' with two columns: 'Gene Locus' and 'NCBI Gene ID'


%%

filename = 'ReconProteinLocus.xlsx';      % Define the file name
data = readcell(filename);                % Read the data into a cell array
geneIDs = string(data(:,1));  % Convert the first column to string array if necessary
loci = data(:,2);  
geneIDs=cellstr(geneIDs)

%%

loci=erase(loci,"'");
% Create a map container for fast searching
% Create a map container for fast searching
mapping = containers.Map(geneIDs, loci);

%%


% Step 2: Import the grRules from your GEM
% Assuming they are in a cell array format
% Assuming the grRules are in a cell array format
grRules = recon.grRules; % Replace with your actual grRules data

%%

for i = 1:length(grRules)
    grRule = grRules{i};
    % Extract all gene IDs using the regular expression that matches the pattern you provided
    geneIdsInRule = regexp(grRule, '\d+\.\d+', 'match');  % This regex matches numbers that include a decimal point and another number
    for j = 1:length(geneIdsInRule)
        geneId = geneIdsInRule{j};
        if mapping.isKey(geneId)
            pattern = ['(?<!\w)', regexptranslate('escape', geneId), '(?!\w)'];
            % Replace gene ID with locus using regexprep, ensuring it matches the whole geneId
            grRule = regexprep(grRule, pattern, mapping(geneId));
        end
    end
    % Update the grRules cell array with the new rule
    grRules{i} = grRule;
end
recon.grRules = grRules;

%%

genesList = recon.genes;
lociList = {};
for i = 1:numel(genesList)
    geneId = genesList{i};
    if mapping.isKey(geneId)
        lociList{i,1} = mapping(geneId);
    else
        lociList{i,1} = geneId; % Retain the old geneID if no corresponding locus is found
    end
end

%%

% Now get the unique values, which will be all strings
uniqueLoci = unique(lociList);

%%

recon.genes=uniqueLoci;

%%

load("iCowDraft(RemovedThermo).mat");
BadGenes={};%Copy paste from the excel Human2CowGeneIds second sheet

%%

[icow, affectedRxns, originalGPRs, deletedReactions]=removeGenesFromModel(cow,BadGenes,'keepReactions',false);

%%

HumanIds={};%Copy paste from the same excel
CowIds={};

%%

mapping = containers.Map(HumanIds, CowIds);

%%

grRules = icow.grRules; % Replace with your actual grRules data

%%

% Step 3: Map gene loci to NCBI gene IDs and update grRules
for i = 1:length(grRules)
    grRule = grRules{i};
    GeneInRule = regexp(grRule, '(\d+\.\d+)', 'match'); % Extract all Genes
    for j = 1:length(GeneInRule)
        Gene = GeneInRule{j};
        if mapping.isKey(Gene)
            % Replace locus with gene ID in the grRule string
            grRule = strrep(grRule, Gene, num2str(mapping(Gene)));
        end
    end
    % Update the grRules cell array with the new rule
    grRules{i} = grRule;
end
icow.grRules=grRules;

%%

genesList=icow.genes;
CowGeneIds={};
for i = 1:numel(genesList)
    geneID = genesList{i};
    if mapping.isKey(geneID)
        CowGeneIds{i,1} = mapping(geneID);
    else
        CowGeneIds{i,1} = 'ID not found'; % Or any other placeholder
    end
end

%%

% Convert all elements in ncbiGeneIds to strings, if they are not already
CowGeneIds = cellfun(@(x) num2str(x), CowGeneIds, 'UniformOutput', false);

% Now get the unique values, which will be all strings
uniqueCowGeneIds = unique(CowGeneIds);

%%

icow.genes=uniqueCowGeneIds;

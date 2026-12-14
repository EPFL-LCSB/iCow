function GeneAnnotations = fetchGeneAnnotations(identifiers, idType)
    % Fetch gene annotations for a list of gene IDs or protein loci and organize them into a structured array.
    %
    % Arguments:
    %   identifiers (cell array or string): List of gene IDs or protein loci or a single gene ID or protein locus as a string
    %   idType (string): 'ID' for gene IDs, 'Locus' for protein loci
    %
    % Returns:
    %   GeneAnnotations (struct): A structured array with fields corresponding to different gene identifiers.

    % Validate input format
    if ischar(identifiers)
        identifiers = {identifiers};  % Convert to cell array if input is a single identifier
    elseif ~iscell(identifiers)
        error('Input must be either a string or a cell array of strings.');
    end
    
    if ~ischar(idType) || ~ismember(idType, {'ID', 'Locus'})
        error('idType must be either ''ID'' or ''Locus''.');
    end

    % Initialize the output structure with predefined fields
    fields = {'RefSeq', 'NCBIGI', 'NCBIProtein', 'CCDS', 'UniProt', 'KeggGene'};
    GeneAnnotations = cell2struct(cell(length(fields), 1), fields, 1);

    % Define the paths to the scripts used to fetch data
    scriptPath = './fetchGenePreciseInfo.sh';
    keggScriptPath = './fetchKeggGeneId.sh';
    pythonScriptPath = './Loci2Id.sh';  % Python script for converting protein locus to gene ID

    % Process each identifier provided in the input
    for i = 1:numel(identifiers)
        identifier = identifiers{i};
        fprintf('Processing Identifier: %s\n', identifier);

        if strcmp(idType, 'Locus')
            % Convert protein locus to gene ID using the Python script
            [status, output] = system(sprintf('%s %s', pythonScriptPath, identifier));
            if status ~= 0
                fprintf('Failed to convert protein locus %s to gene ID.\n', identifier);
                continue;
            end
            geneId = strtrim(output);
            if contains(geneId, 'Not Found') || contains(geneId, 'Error')
                fprintf('No gene ID found for protein locus %s. Skipping...\n', identifier);
                continue;  % Skip further processing for this identifier
            end
        else
            geneId = identifier;  % Use the identifier directly if it's a gene ID
        end

        % Fetch gene data and KEGG ID
        csv_file = sprintf('gene_%s_records.csv', geneId);
        commandStr = sprintf('%s %s', scriptPath, geneId);
        system(commandStr);

        keggCommandStr = sprintf('%s %s', keggScriptPath, geneId);
        [~, keggOutput] = system(keggCommandStr);
        keggGeneId = strtrim(extractAfter(keggOutput, ':'));
        if isempty(keggGeneId) || contains(keggGeneId, 'not found')
            keggGeneId = {};
        end

        % Check and parse the CSV file
        if exist(csv_file, 'file')
            opts = detectImportOptions(csv_file, 'Delimiter', ',');
            opts = setvartype(opts, 'string');  % Ensure all data is read as text
            data = readtable(csv_file, opts);

            delete(csv_file);  % Delete the CSV file after processing
            fprintf('Deleted CSV file: %s\n', csv_file);

            for idx = 1:height(data)
                identifierType = strrep(data.Identifier{idx}, ' ', '');
                if ismissing(data.IDs(idx))
                    ids = {};
                else
                    ids = data.IDs{idx};
                end

                if ismember(identifierType, fields)
                    GeneAnnotations.(identifierType){i, 1} = ids;
                else
                    warning('Unknown identifier type: %s', identifierType);
                end
            end

            GeneAnnotations.KeggGene{i, 1} = keggGeneId;
        else
            error('CSV file does not exist: %s', csv_file);
        end
    end

    disp('Gene annotations have been successfully loaded and processed.');
end

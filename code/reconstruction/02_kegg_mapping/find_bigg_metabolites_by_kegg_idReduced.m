function bigg_metabolites = find_bigg_metabolites_by_kegg_idReduced(kegg_ids, bigg_metabolites_file)
    % Read the BiGG metabolites file
    bigg_data = readtable(bigg_metabolites_file, 'Delimiter', '\t', 'ReadVariableNames', true);

    % Define the URLs for accessing KEGG and BiGG databases
    kegg_url = 'http://rest.kegg.jp/get/';
    bigg_url = 'http://bigg.ucsd.edu/api/v2/search?query=';

    % Initialize an empty cell array to store the found BiGG metabolite IDs
    bigg_metabolites = {};

    % Set web options for requests, including a timeout value of 60 seconds
    options = weboptions('Timeout', 60);

    % If the input is a string, wrap it in a cell array
    if ischar(kegg_ids)
        kegg_ids = {kegg_ids};
    end

    % Iterate through the list of KEGG IDs
    for k = 1:length(kegg_ids)
        try
            disp(k) % Display the current iteration number

            % Get the current KEGG ID
            kegg_id = kegg_ids{k};

            % Initialize a flag to indicate if a match was found
            found = false;

            % Iterate through the rows of the BiGG data and extract the BiGG metabolite IDs
            for i = 1:height(bigg_data)
                % Get the database links column for the current row
                database_links = bigg_data{i, 'database_links'}{1};

                % Create a pattern to match the KEGG compound link for the current KEGG ID
                kegg_pattern = strcat('KEGG Compound: http://identifiers.org/kegg.compound/', kegg_id);

                % Check if the database links contain the KEGG compound link pattern
                if contains(database_links, kegg_pattern)
                    % Get the BiGG metabolite ID for the current row
                    bigg_metabolite_id = bigg_data{i, 'universal_bigg_id'}{1};

                    % Add the BiGG metabolite ID to the result list
                    bigg_metabolites{k} =  bigg_metabolite_id;

                    % Set the found flag to true
                    found = true;
                    break

                    % Stop searching for this KEGG ID, since a match was found
                end
            end
            if found==false
                bigg_metabolites = [bigg_metabolites; 'not_Found'];
                
            end
        end
    end
end

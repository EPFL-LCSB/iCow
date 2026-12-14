function bigg_metabolites = find_bigg_metabolites_by_kegg_ids(kegg_ids, bigg_metabolites_file)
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
                    bigg_metabolites = [bigg_metabolites; bigg_metabolite_id];

                    % Set the found flag to true
                    found = true;

                    % Stop searching for this KEGG ID, since a match was found
                    break;
                end
            end

            % If not found in the universal list, query by name
            if ~found
                % Create the KEGG query URL for the current KEGG ID
                kegg_query = [kegg_url, kegg_id];

                % Send a request to the KEGG REST API to retrieve information for the KEGG ID
                kegg_result = webread(kegg_query, options);

                % Trim unnecessary information from the KEGG result
                trimmed_result = regexprep(kegg_result, 'FORMULA[\s\S]*|COMMENT[\s\S]*|COMPOSITION[\s\S]*|REACTION[\s\S]*', '');

                % Extract compound names from the trimmed KEGG result
                name_pattern = 'NAME\s+(.+)\n';
                name_str = regexp(trimmed_result, name_pattern, 'once', 'tokens');

                                % Check if no name is found for the KEGG ID
                if isempty(name_str)
                    warning('No name found for KEGG ID %s', kegg_id);
                    bigg_metabolites = [bigg_metabolites; 'Not found'];
                    continue % Skip to the next KEGG ID
                end

                % Extract the formula from the original KEGG result
                formula_pattern = 'FORMULA\s+(.+)\n';
                trimmed_result = regexprep(kegg_result, 'EXACT_MASS[\s\S]*', '');
                formula_str = regexp(trimmed_result, formula_pattern, 'once', 'tokens');

                % Get the KEGG formula
                if isempty(formula_str)
                    kegg_formula = {};
                else
                    kegg_formula = formula_str{1};
                end

                % Split the compound names by semicolon
                names = strsplit(name_str{1}, ';');

                % Remove leading and trailing whitespaces from each name
                names = cellfun(@strtrim, names, 'UniformOutput', false);
                names = transpose(names);
                found = false;

                % Initialize variables to store the most similar BiGG name and its corresponding ID
                most_similar_name = '';
                most_similar_id = '';
                most_similar_score=0;
                % Search for a match in the BiGG database using the compound names
                for j = 1:length(names)
                    % Reset the found flag to false for each name
                    name = names{j};

                    % Create the BiGG search query URL using the current name
                    bigg_query = [bigg_url, urlencode(name), '&search_type=metabolites'];

                    % Send a request to the BiGG API to search for metabolites
                    bigg_result = webread(bigg_query, options);

                    % Check if any matches are found in the BiGG database
                    if bigg_result.results_count > 0
                        % Iterate through the BiGG results
                        for r = 1:length(bigg_result.results)
                            % Get the BiGG metabolite ID for the current result
                            bigg_metabolite_id = bigg_result.results(r).bigg_id;

                            % Get the formula for the BiGG metabolite ID
                            bigg_formula_query = ['http://bigg.ucsd.edu/api/v2/universal/metabolites/' bigg_metabolite_id];
                            bigg_formula_result = webread(bigg_formula_query, options);
                            if length(bigg_formula_result.formulae) > 1
                                bigg_formula = bigg_formula_result.formulae{1};
                            else
                                bigg_formula = bigg_formula_result.formulae;
                            end

                            % Check if the formulas match between KEGG and BiGG
                            if strcmpi(kegg_formula, bigg_formula)
                                % Add the BiGG metabolite ID to the result list
                                bigg_metabolites = [bigg_metabolites; bigg_metabolite_id];

                                % Set the found flag to true
                                found = true;

                                % Break out of the results loop
                                break;
                            end

%                             % Calculate the similarity score between the KEGG name and BiGG name
%                             similarity_score = string_similarity(name, bigg_result.results(r).name);
% 
%                             % Check if the current BiGG name is more similar than the previous ones
%                             if similarity_score > most_similar_score
%                                 % Update the most similar name and its corresponding ID
%                                 most_similar_name = bigg_result.results(r).name;
%                                 most_similar_id = bigg_metabolite_id;
%                                 most_similar_score=similarity_score;
%                             end
                        end

                        % If a formula match is not found, but a similar name is found
                        
                    end
                    
                    % If a match is found, no need to continue searching with other names
                    if found
                        break;
                    end
                end
%                 if ~found && ~isempty(most_similar_id)
%                     % Add the most similar BiGG metabolite ID to the result list
%                     bigg_metabolites = [bigg_metabolites; strcat(most_similar_id,'.no_Formula_Found')];
%                     warning('no Formula match was found for %s. BiGG ID added according to levenchtein distance of %s', kegg_id,most_similar_score);
%                     % Set the found flag to true
%                     found = true;
%                 end
                % If no match is found in the BiGG database, add "Not found" to the result list
                if ~found
                    bigg_metabolites = [bigg_metabolites; 'Not found'];
                    warning('%s: No match found in the BiGG database', kegg_id);
                end
            end
        catch ME
            % Handle any errors that occur during processing of the KEGG ID
            warning('Error occurred during processing KEGG ID %s: %s', kegg_id, ME.message);
            bigg_metabolites = [bigg_metabolites; 'Error occurred'];
        end
    end
end

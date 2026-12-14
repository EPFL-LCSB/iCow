function bigg_ids = kegg_to_bigg(kegg_ids)
    kegg_url = 'http://rest.kegg.jp/get/';
    bigg_url = 'http://bigg.ucsd.edu/api/v2/search?query=';
    bigg_ids = {};

    % Iterate over the KEGG compound IDs
    for i = 1:length(kegg_ids)
        kegg_id = kegg_ids{i};
        kegg_query = [kegg_url, kegg_id];
        kegg_result = webread(kegg_query);
        trimmed_result = regexprep(kegg_result, 'FORMULA[\s\S]*', '');

        % Extract compound names
        name_pattern = 'NAME\s+(.+)\n';
        name_str = regexp(trimmed_result, name_pattern, 'once', 'tokens');
        if isempty(name_str)
            warning('No name found for KEGG ID %s', kegg_id);
            continue
        end

        % Split the names by semicolon
        names = strsplit(name_str{1}, ';');

        % Remove leading and trailing whitespaces from each name
        names = cellfun(@strtrim, names, 'UniformOutput', false);
        names = transpose(names);

        % Search for a match in the BiGG database
        found = false;
        for j = 1:length(names)
            name = names{j};
            bigg_query = [bigg_url, urlencode(name), '&search_type=metabolites'];
            bigg_result = webread(bigg_query);

            % Check if a match is found
            if bigg_result.results_count > 0
                bigg_id = bigg_result.results(1).bigg_id;
                bigg_ids{end + 1} = bigg_id;
                found = true;
                break
            end
        end

        if ~found
            warning('No match found in BiGG for KEGG ID %s', kegg_id);
        end
    end
    bigg_ids = transpose(bigg_ids);
end

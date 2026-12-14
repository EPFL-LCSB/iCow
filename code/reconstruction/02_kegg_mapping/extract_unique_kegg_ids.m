function unique_kegg_ids = extract_unique_kegg_ids(formulas)
% Initialize a cell array to store unique KEGG IDs
unique_kegg_ids = {};

% Iterate through the formulas
for i = 1:length(formulas)
    formula = formulas{i};
    
    % Use regular expression to find all KEGG IDs in the formula
    kegg_ids = regexp(formula, '[CG]\d{5}', 'match');
    
    % Add unique KEGG IDs to the list
    for j = 1:length(kegg_ids)
        kegg_id = kegg_ids{j};
        if ~any(strcmp(unique_kegg_ids, kegg_id))
            unique_kegg_ids = [unique_kegg_ids; kegg_id];
        end
    end
end
end

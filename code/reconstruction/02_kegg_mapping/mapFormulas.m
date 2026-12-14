function [newFormulas] = mapFormulas(oldFormulas, kegg2bigg)

% Initialize an empty cell array for the new formulas
newFormulas = cell(size(oldFormulas));

% Loop over each formula
for k = 1:numel(oldFormulas)

    % Get the current formula
    oldFormula = oldFormulas{k};

    % Split the formula by spaces to get each part
    parts = split(oldFormula);

    % Initialize an empty cell array for the new parts
    newParts = cell(size(parts));

    % Loop over each part
    for i = 1:numel(parts)

        % Get the current part
        part = parts{i};

        % Check if the part is a KEGG ID by looking it up in the table
        idx = find(ismember(kegg2bigg(:, 1), part));

        if isempty(idx)
            % If the part is not a KEGG ID, keep it as it is
            newParts{i} = part;
        else
            % If the part is a KEGG ID, replace it with the corresponding BiGG ID
            % and append '_c' for compartmentalization
            newParts{i} = [kegg2bigg{idx, 2}, '_c'];
        end
    end

    % Combine the new parts into a single string
    newFormulas{k} = strjoin(newParts);
end
end

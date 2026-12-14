function nestedCellToExcel(nestedCellArray, filename)
    % Initialize an empty cell array for result
    result = cell(size(nestedCellArray));

    % Loop over the cell array
    for i = 1:size(nestedCellArray, 1)
        for j = 1:size(nestedCellArray, 2)
            if iscell(nestedCellArray{i,j})
                % If the element is a cell array, add each of its elements to the row
                for k = 1:numel(nestedCellArray{i,j})
                    result{i, j + k - 1} = nestedCellArray{i,j}{k};
                end
            else
                % If the element is not a cell array, add it to the result
                result{i,j} = nestedCellArray{i,j};
            end
        end
    end

    % Fill any empty cells with NaNs or blanks, as appropriate
    for i = 1:size(result, 1)
        for j = 1:size(result, 2)
            if isempty(result{i, j})
                if isnumeric(result{i, 1})
                    result{i, j} = NaN;
                else
                    result{i, j} = '';
                end
            end
        end
    end

    % Write the reshaped cell array to an Excel file
    writecell(result, filename);
end

% Function to calculate the Levenshtein distance between two strings
function distance = levenshteinDistance(str1, str2)
    m = length(str1);
    n = length(str2);

    % Initialize the distance matrix
    d = zeros(m + 1, n + 1);

    % Initialize the first row and column
    d(1, :) = 0:n;
    d(:, 1) = 0:m;

    % Compute the distance matrix
    for j = 2:n + 1
        for i = 2:m + 1
            if str1(i - 1) == str2(j - 1)
                d(i, j) = d(i - 1, j - 1);
            else
                substitution_cost = 1;
                d(i, j) = min([d(i - 1, j) + 1, d(i, j - 1) + 1, d(i - 1, j - 1) + substitution_cost]);
            end
        end
    end

    % Return the Levenshtein distance
    distance = d(m + 1, n + 1);
end

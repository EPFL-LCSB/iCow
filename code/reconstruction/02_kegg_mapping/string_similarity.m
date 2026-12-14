% Function to calculate string similarity score using Levenshtein distance
function similarity_score = string_similarity(str1, str2)
    % Calculate the Levenshtein distance between the two strings
    distance = levenshteinDistance(str1, str2);

    % Calculate the similarity score based on the distance
    similarity_score = 1 - (distance / max(length(str1), length(str2)));
end

function enzymes = split_enzymes(list)
    enzymes = {};
    for i = 1:numel(list)
        cell_enzymes = regexp(list{i}, ';|or', 'split');
        enzymes = [enzymes, cell_enzymes];
    end
end

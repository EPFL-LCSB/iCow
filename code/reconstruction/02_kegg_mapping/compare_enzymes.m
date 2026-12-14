function [enzymes_not_in_our_list] = compare_enzymes(kegg_list, our_list)
    kegg_enzymes = split_enzymes(kegg_list);
    our_enzymes = split_enzymes(our_list);

    enzymes_not_in_our_list = setdiff(kegg_enzymes, our_enzymes, 'stable');
end

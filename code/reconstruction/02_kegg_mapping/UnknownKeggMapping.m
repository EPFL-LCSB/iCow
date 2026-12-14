KEGG2BeMapped=setdiff(bta.rxns,UniqueKeggIds);

%%

formulas=printRxnFormula(bta,KEGG2BeMapped);
glycans=find(contains(formulas,'G'));

%%

glycans=KEGG2BeMapped(glycans);

%%

KEGG2BeMapped=setdiff(KEGG2BeMapped,glycans);

%%

Formulas=printRxnFormula(bta,KEGG2BeMapped);

%%

KeggIDs=extract_unique_kegg_ids(Formulas);

%%

Bigg2=find_bigg_metabolites_by_kegg_idReduced(KeggIDs,'bigg_models_metabolites.txt');

%%

% annotations=fetch_MetaNetx_annotations(KeggIDs)
annotations=fetch_ModelSEED_annotations_optimized(KeggIDs);

%%

% Define the cell arrays BiGG and BiGG2
BiGG = Bigg;
BiGG2 = annotations.BiGG;
output2 = cell(size(BiGG2));
for i = 1:length(BiGG2)
    if iscell(BiGG2{i}) && numel(BiGG2{i}) == 1
        % If the element is a cell and specifically a 1x1 cell, convert to string
        output2{i} = cell2mat(BiGG2{i});
    else
        % If the element is not a cell, it is assumed to already be a string
        output2{i} = BiGG2{i};
    end
end
BiGG2=output2;
% Initialize the output cell array
output = cell(size(BiGG));

% Loop through the elements of BiGG2 and apply the rules
for i = 1:length(BiGG2)
   
    if strcmp(BiGG2{i}, 'Not found')
        % Rule 3: BiGG2 element is 'Not found', copy BiGG element
        output{i} = Bigg2{i};
    elseif contains(Bigg2{i}, '.no_Formula_Found')
        % Rule 4: BiGG element contains '.no_Formula_Found'
        if ~any(strcmp(BiGG2{i}, 'Not found'))
            output{i} = BiGG2{i}; % Take BiGG2 element unless it's 'Not found'
        else
            output{i} = Bigg2{i};
        end
    elseif strcmp(Bigg2{i}, BiGG2{i})
        % Rule 2: Elements are exactly the same
        output{i} = Bigg2{i};
    elseif ~isstr(BiGG2{i})
        % Rule 1: BiGG2 element is a 'nx1 cell', copy BiGG element
        output{i} = Bigg2{i};
    else
        % Default case: Use BiGG2 element when none of the above conditions are met
        output{i} = BiGG2{i};
    end
end

% Display the output
disp(output);

%%

output=replace(output,'_cho','_hs')

%%

% Step 2: Process the mappings
mapping = containers.Map(KeggIDs, output);


%%

% Define your formulas
formulas = Formulas;

%%

% Step 3: Modify the formulas
modifiedFormulas = strings(size(formulas));
for i = 1:length(formulas)
    formula = formulas{i};
    splitFormula = split(formula);
    for j = 1:length(splitFormula)
        keggID = splitFormula{j};
        if isKey(mapping, keggID)
            biggID = mapping(keggID);
            if contains(biggID, 'not_Found')
                biggID = keggID; % retain KEGG ID
            end
            splitFormula{j} = [biggID, '_c']; % append '_c'
        end
    end
    modifiedFormulas(i) = strjoin(splitFormula);
end

%%

% Step 2 and 3: Check each formula and remove if it contains KEGG IDs
ContaminatedFormulas = {};
AllBiGGFormulas= {};
for i = 1:length(modifiedFormulas)
    formula = modifiedFormulas{i};
    containsKeggID = any(cellfun(@(x) contains(formula, x), KeggIDs));
    if containsKeggID
        ContaminatedFormulas{end+1,1} = formula; % Add formula if it doesn't contain KEGG ID
    end
    if ~containsKeggID
        AllBiGGFormulas{end+1,1} = formula; % Add formula if it doesn't contain KEGG ID
    end
end

%%

for i=1:numel(remainingKEGG)
    f=find(ismember(btaRaven.rxns,remainingKEGG(i)));
    EC(i,1)=btaRaven.eccodes(f);
    grRules(i,1)=btaRaven.grRules(f);
    subSystem(i,1)=btaRaven.subSystems(f);
    Name(i,1)=btaRaven.rxnNames(f);
end

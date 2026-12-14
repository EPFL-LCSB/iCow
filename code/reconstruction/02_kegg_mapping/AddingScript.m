Cowind=[];
for i=1:numel(KEGGIDs)
    f=find(ismember(bta.rxns,KEGGIDs{i}));
    Cowind(i)=f;
end

%%

f=find(contains(bta.genes,{'XP_'}));

%%

test=bta;
test=removeGenesFromModel(test,bta.genes(f));

%%

f=[];
for i=1:numel(test.grRules)
    value=test.grRules{i};
    if isempty(value)
        f=[f i];
    end
end
f=transpose(f);

%%

exclGenes=bta.grRules(f);

%%

data=exclGenes;
split_data = {}; % Initialize an empty cell array to store the split data
for i = 1:length(data)
    records = regexp(data{i}, '\s*or\s*|\s*and\s*', 'split');
    split_data = [split_data records]; % Append the records individually to the split_data array
end
split_data=transpose(split_data);
split_data=erase(split_data,{'(',')'})
split_data = unique(split_data, 'stable'); % Remove duplicates while preserving order

%%

Genes=bta.genes(find(contains(bta.genes,{'XP_'})));
exclGenes=setdiff(Genes,split_data);

%%

test=bta;
test=removeGenesFromModel(test,exclGenes);

%%

f=[];
for i=1:numel(test.grRules)
    value=test.grRules{i};
    if isempty(value)
        f=[f i];
    end
end
f=transpose(f);

%%

bta=test;

%%

RxnsID1=Kegg2BiggPresentUnique.id;
rxnNames=Kegg2BiggPresentUnique.name;
GRrules=bta.grRules(Cowind);
Formula=all_formulasUnique;
subSystem=bta.subSystems(Cowind)
Enzymes=EC;
stoich=extract_stoichiometries(Formula);
lb=bta.lb(Cowind);
ub=bta.ub(Cowind);
rev=bta.rev(Cowind);

%%

extraRxns=intersect(iCow.rxns,RxnsID1)
for i = 1:numel(RxnsID1)
    Id = char(RxnsID1(i));
    reaction_formula = char(Formula(i));
    reaction_name = char(rxnNames(i));
    EC=Enzymes(i);
    GR=char(GRrules(i));  
    subs=subSystem{i};
    stoichx=stoich{i};
    if ismember(Id,extraRxns)
        continue
    end
    % Add the exchange reaction to the model
    iCow = addReaction(iCow,Id, 'reactionFormula', reaction_formula,...
        'reversible', rev(i), 'lowerBound', lb(i), 'upperBound', ub(i),...
        'subSystem', subs, 'reactionName', reaction_name,'geneRule',GR, ...
        'stoichCoeffList',stoichx);
    f=find(ismember(iCow.rxns,Id));
    iCow.rxnECNumbers(f)=EC;
end


%%


%2nd Addition
ind=find(ismember(bta.rxns,KEGG2BeMapped));
rxnsAdded=KEGG2BeMapped;
Enzymes=bta.eccodes(ind);
GRrules=bta.grRules(ind);
rxnNames=bta.rxnNames(ind);
Formula=modifiedFormulas;
lb=bta.lb(ind);
ub=bta.ub(ind);
rev=bta.rev(ind);
subSystem=bta.subSystems;
stoich=extract_stoichiometries(Formula);

%%

for i = 1:numel(rxnsAdded)
    Id = char(rxnsAdded(i));
    reaction_formula = char(Formula(i));
    reaction_name = char(rxnNames(i));
    EC=Enzymes(i);
    GR=char(GRrules(i));  
    subs=subSystem{i};
    stoichx=stoich{i};
    lbx=lb(i);
    ubx=ub(i);
    revx=rev(i);
    % Add the exchange reaction to the model
    iCow = addReaction(iCow,Id, 'reactionFormula', reaction_formula,...
        'reversible', revx, 'lowerBound', lbx, 'upperBound', ubx,...
        'subSystem', subs, 'reactionName', reaction_name,'geneRule',GR, ...
        'stoichCoeffList',stoichx);
    f=find(ismember(iCow.rxns,Id));
    iCow.rxnECNumbers(f)=EC;
end

%%

Genesfiltered={};

%%

f=find(contains(GRrules,Genesfiltered));
GRrulesKazuma=GRrules(f);
RxnsKazuma=RxnsKazuma(f);

%%

f=find(ismember(recon.rxns,RxnsKazuma));
rxns=recon.rxns(f);
Enzymes=recon.rxnECNumbers(f);
GRrules=recon.grRules(f);
rxnNames=recon.rxnNames(f);
Formula=printRxnFormula(recon,rxns);
lb=recon.lb(f);
ub=recon.ub(f);
rev=recon.rev(f);
subSystem=recon.subSystems;
stoich=extract_stoichiometries(Formula);

%%

for i = 1:numel(rxns)
    Id = char(rxns(i));
    reaction_formula = char(Formula(i));
    reaction_name = char(rxnNames(i));
    EC=Enzymes(i);
    GR=char(GRrules(i));  
    subs=subSystem{i};
    stoichx=stoich{i};
    lbx=lb(i);
    ubx=ub(i);
    revx=rev(i);
    % Add the exchange reaction to the model
    iCow = addReaction(iCow,Id, 'reactionFormula', reaction_formula,...
        'reversible', revx, 'lowerBound', lbx, 'upperBound', ubx,...
        'subSystem', subs, 'reactionName', reaction_name,'geneRule',GR, ...
        'stoichCoeffList',stoichx);
    f=find(ismember(iCow.rxns,Id));
    iCow.rxnECNumbers(f)=EC;
end

%%

f=find(ismember(recon.rxns,'biomass'));
Enzymes=recon.rxnECNumbers(f);
rxn=recon.rxns(f);
GRrules=recon.grRules(f);
rxnNames=recon.rxnNames(f);
Formula=printRxnFormula(recon,recon.rxns(f));
lb=recon.lb(f);
ub=recon.ub(f);
rev=recon.rev(f);
subSystem=recon.subSystems;
stoich=extract_stoichiometries(Formula);
% Add the exchange reaction to the model
iCow = addReaction(iCow,char(rxn), 'reactionFormula', char(Formula),...
    'reversible', 0, 'lowerBound', 0, 'upperBound', 50,...
    'subSystem', 'Biomass_Reaction', 'reactionName', 'BiomassRxn');

%%

f=find(ismember(recon.rxns,'ATPM'));
rxn=recon.rxns(f);
rxnNames=recon.rxnNames(f);
Formula=printRxnFormula(recon,recon.rxns(f));
% Add the exchange reaction to the model
iCow = addReaction(iCow,char(rxn), 'reactionFormula', char(Formula),...
    'reversible', 0, 'lowerBound', 1.07, 'upperBound', 50,...
    'subSystem', 'ATP Maintenance', 'reactionName', 'BiomassRxn');

%%

f=find(ismember(iCow.rxns,'biomass'));
iCow.c(f)=1

%%

% Step 2: Process the mappings
mapping = containers.Map(Genesfiltered, MappedGenes);


%%

% Map each item in the list
for i = 1:length(GRrules)
    mapped_list{i} = map_expression(GRrules{i}, mapping);
end

%%


% Remove empty elements from the mapped list
mapped_list = mapped_list(~cellfun('isempty', mapped_list));

%%

% Function to map individual elements

%%

function mapped_str = map_element(element, mapping)
    if isKey(mapping, element)
        mapped_str = mapping(element);
    else
        mapped_str = ''; % Indicating removal
    end
end

% Function to handle the entire expression
function result = map_expression(expression, mapping)
    % Tokenize the expression based on 'or' and 'and'
    tokens = regexp(expression, '(\d+\.\d+)', 'match');
    non_tokens = regexp(expression, '([^\d\.]+)', 'match');
    
    % Map each token
    for k = 1:length(tokens)
        tokens{k} = map_element(tokens{k}, mapping);
    end
    
    % Reconstruct the expression
    result = '';
    token_idx = 1;
    non_token_idx = 1;
    while token_idx <= length(tokens) || non_token_idx <= length(non_tokens)
        if non_token_idx <= length(non_tokens)
            if token_idx <= length(tokens) && ~isempty(tokens{token_idx})
                result = [result tokens{token_idx}];
                token_idx = token_idx + 1;
            end
            if non_token_idx <= length(non_tokens)
                result = [result non_tokens{non_token_idx}];
                non_token_idx = non_token_idx + 1;
            end
        else
            if token_idx <= length(tokens) && ~isempty(tokens{token_idx})
                result = [result tokens{token_idx}];
                token_idx = token_idx + 1;
            else
                token_idx = token_idx + 1;
            end
        end
    end
    
    % Clean up the result by removing extra operators
    result = regexprep(result, '\bor\b\s*$', '');
    result = regexprep(result, '^\s*\bor\b', '');
    result = regexprep(result, '\band\b\s*$', '');
    result = regexprep(result, '^\s*\band\b', '');
    result = strtrim(result);
end

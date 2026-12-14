%1st Addition
rxnNames={};
subsystems={};
rev={};
lb={};
ub={};
GFrxns={};
Formula={};
DBmodel=model;

%%

for i=1:numel(GFrxns)
    idx=find(ismember(DBmodel.rxns,GFrxns{i}));
    rxnNames(i,1)=DBmodel.rxnNames(idx);
    subsystems(i,1)=DBmodel.subSystems(idx);
    rev{i,1}=DBmodel.rev(idx);
    lb{i,1}=DBmodel.lb(idx);
    ub{i,1}=DBmodel.ub(idx);
    Formula(i,1)=printRxnFormula(DBmodel,GFrxns{i});
    Enzymes(i,1)=DBmodel.rxnECNumbers(idx);
end
stoich=extract_stoichiometries(Formula);

%%

rmpath(genpath(getenv('MATTFA_ROOT')));
for i = 1:numel(GFrxns)
    Id = char(GFrxns(i));
    reaction_formula = char(Formula(i));
    reaction_name = char(rxnNames(i));
    EC=Enzymes(i);
    if isempty(grRules{i})
        GR = '';
    else
        GR=char(grRules{i});
    end
    lbx=cell2mat(lb(i));
    ubx=cell2mat(ub(i));
    subs=subsystems(i);
    revx=cell2mat(rev(i));
    stoichx=stoich{i};
    % Add the exchange reaction to the DBmodel
    iCow = addReaction(iCow,Id, 'reactionFormula', reaction_formula,...
        'reversible', revx, 'lowerBound', lbx, 'upperBound', ubx,...
        'subSystem', subs, 'reactionName', reaction_name,'geneRule',GR, ...
        'stoichCoeffList',stoichx);
    f=find(ismember(iCow.rxns,Id));
    iCow.rxnECNumbers(f)=EC;
end
addpath(genpath(getenv('MATTFA_ROOT')))%adding matTFA to matlab, i already

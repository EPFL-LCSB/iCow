f=find(contains(recon.rxnNames,'Exchange of'));
rxnNames=recon.rxnNames(f);
rxns=recon.rxns(f);
Formula=printRxnFormula(recon,rxns);

%%

Missing=setdiff(rxns,iCow.rxns);
f=find(ismember(recon.rxns,Missing));
rxnNames=recon.rxnNames(f);
Formula=printRxnFormula(recon,rxns);

%%

for i = 1:numel(Missing)
    Id = char(Missing(i));
    reaction_formula = char(Formula(i));
    reaction_name = char(rxnNames(i));
    % Add the exchange reaction to the recon
    iCow = addReaction(iCow,Id, 'reactionFormula', reaction_formula,...
        'reversible', 1, 'lowerBound', 0, 'upperBound', 50,...
        'subSystem', 'Exchanges', 'reactionName', reaction_name);
end

%%

%RPMI Media (5RxnsMissing)
for i = 1:numel(EXC)
    Id = char(EXC(i));
    reaction_formula = char(Formula(i));
    reaction_name = char(Name(i));
    % Add the exchange reaction to the recon
    iCow = addReaction(iCow,Id, 'reactionFormula', reaction_formula,...
        'reversible', 1, 'lowerBound', -10, 'upperBound', 50,...
        'subSystem', 'Exchanges', 'reactionName', reaction_name);
end

%%

f=find(contains(recon.rxnNames,{'transport','Transport'}));
rxnNames=recon.rxnNames(f);
rxns=recon.rxns(f);
Formula=printRxnFormula(recon,rxns);

%%

Missing=setdiff(rxns,iCow.rxns);
f=find(ismember(recon.rxns,Missing));
rxnNames=recon.rxnNames(f);
Formula=printRxnFormula(recon,Missing);

%%

for i = 1:numel(Missing)
    Id = char(Missing(i));
    reaction_formula = char(Formula(i));
    reaction_name = char(rxnNames(i));
    % Add the exchange reaction to the recon
    iCow = addReaction(iCow,Id, 'reactionFormula', reaction_formula,...
        'reversible', 1, 'lowerBound', -50, 'upperBound', 50,...
        'subSystem', 'Exchanges', 'reactionName', reaction_name);
end

%%

iCow.comps = {'c'; 'e'; 'g';'i';'l';'m';'n';'r';'x';'p'};
f = find(contains(iCow.mets, '_c'));
iCow.metComps(f,:) = 1;
iCow.metCompSymbol(f,:) = {'c'};
f = find(contains(iCow.mets, '_e'));
iCow.metComps(f,:) = 2;
iCow.metCompSymbol(f,:) = {'e'};
f = find(contains(iCow.mets, '_g'));
iCow.metComps(f,:) = 3;
iCow.metCompSymbol(f,:) = {'g'};
f = find(contains(iCow.mets, '_i'));
iCow.metComps(f,:) = 4;
iCow.metCompSymbol(f,:) = {'i'};
f = find(contains(iCow.mets, '_l'));
iCow.metComps(f,:) = 5;
iCow.metCompSymbol(f,:) = {'l'};
f = find(contains(iCow.mets, '_m'));
iCow.metComps(f,:) = 6;
iCow.metCompSymbol(f,:) = {'m'};
f = find(contains(iCow.mets, '_n'));
iCow.metComps(f,:) = 7;
iCow.metCompSymbol(f,:) = {'n'};
f = find(contains(iCow.mets, '_r'));
iCow.metComps(f,:) = 8;
iCow.metCompSymbol(f,:) = {'r'};
f = find(contains(iCow.mets, '_x'));
iCow.metComps(f,:) = 9;
iCow.metCompSymbol(f,:) = {'x'};
f = find(contains(iCow.mets, '_p'));
iCow.metComps(f,:) = 10;
iCow.metCompSymbol(f,:) = {'p'};

%%

conflict.confS = {};
S = iCow.S;
ind = 1:length(iCow.rxns);
Smat = sparse((S).');
[~,iS,~] = unique(Smat,'rows','stable');
removedRxn1 = find(~ismember(ind,iS));
duplicaterxns=iCow.rxns(removedRxn1);
removedRxn1 = removedRxn1(removedRxn1>length(sourceModel.rxns));

%%

conflict.confS = {};
S = iCow.S;  % Assuming 'S' is the stoichiometry matrix from the 'iCow' structure
ind = 1:length(iCow.rxns);  % Reaction indices
Smat = sparse(S.');  % Transpose and convert S to sparse matrix for efficiency
[~, iS, jS] = unique(Smat, 'rows', 'stable');  % Get indices of unique stoichiometries
removedRxn1 = find(~ismember(ind, iS));  % Find indices of removed reactions

% Extract duplicate reactions' names
duplicaterxns = iCow.rxns(removedRxn1);

% To find which reactions are duplicates of each other:
duplicate_groups = cell(length(iS), 1);  % Preallocate cell array for duplicate groups
for k = 1:length(iS)
    duplicate_groups{k} = iCow.rxns(jS == k);  % Group reactions that are duplicates
end

% If you want to focus only on the reactions that have duplicates:
duplicate_groups = duplicate_groups(cellfun(@numel, duplicate_groups) > 1);

% Display the duplicate groups
disp('Duplicate reaction groups:');
for i = 1:length(duplicate_groups)
    fprintf('Group %d: ', i);
    disp(duplicate_groups{i});
end

%%

% Initialize IDs cell array
IDs = cell(numel(duplicate_groups), 1);

% Extract data from cells
index = 1;
for i = 1:size(duplicate_groups, 1)
    IDs{index} = duplicate_groups{i}{1};
    index = index + 1;
    IDs{index} = duplicate_groups{i}{2};
    index = index + 1;
end

% Display the resulting IDs cell array
disp(IDs);


%%

iCow=removeRxns(iCow,RmRxns);

%%

model=removeDeadEnds(iCow);

%%

model=iCow;
model=changeRxnBounds(model,model.rxns(ans),0,'l');

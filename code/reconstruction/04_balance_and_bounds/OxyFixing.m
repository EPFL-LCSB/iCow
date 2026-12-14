rxns={};
rev={};
Formula={};
EC={};
rev=cell2mat(rev);
open rxns
open rev
open Formula
open EC

%%

model=lur;
model=removeReactions(model,'R09077');
% model=changeRxnBounds(model,'R09077',0,'l');
stoich=extract_stoichiometries(Formula);
rmpath(genpath(getenv('MATTFA_ROOT')));
for i = 1:length(rxns)
model= addReaction(model,rxns{i},'reactionFormula',Formula{i,1},...
    'reversible',rev(i,1),'lowerBound',-100,'upperBound',100,...
    'subSystem','GapFilled','stoichCoeffList',stoich{i});
end
addpath(genpath(getenv('MATTFA_ROOT')))%adding matTFA to matlab, i already
% Assign compartment symbols to metabolites in the model
f = find(contains(model.mets, '_c'));
model.metComps(f,:) = 1;
model.metCompSymbol(f,:) = {'c'};
f = find(contains(model.mets, '_p'));
model.metComps(f,:) = 2;
model.metCompSymbol(f,:) = {'p'};
f = find(contains(model.mets, '_e'));
model.metComps(f,:) = 3;
model.metCompSymbol(f,:) = {'e'};
model.metSEEDID = model.mets; 
model.metSEEDID = strrep(model.metSEEDID,'_c',''); 
model.metSEEDID = strrep(model.metSEEDID,'_e',''); 
model.metSEEDID = strrep(model.metSEEDID,'_p',''); 
model.metSEEDID = strrep(model.metSEEDID,' ',''); 
f=find(ismember(model.rxns,rxns));
model.rxnECNumbers(f)=EC;
model.rxnECNumbers=erase(model.rxnECNumbers,'ec-code/');
optimizeCbModel(model)

%%

rxnslb={};
rxnsUb={};
rxnboth={};
delete 'Oxygen containing reactions modified.xlsx'
model=FixFaultyOxygenCycles(model)


%%

model=changeRxnBounds(model,model.rxns(find(contains(model.rxns,'EXC'))),0,'l');
for i=1:numel(EXC)
    f=find(ismember(model.rxns,EXC{i}));
    model.lb(f)=lbPTYGVitaminConstrained(i);
end
model=changeRxnBounds(model,'EXC_BOTH_C00007_e',0,'l');
optimizeCbModel(model)
delete 'Oxygen containing reactions modified.xlsx'
model=FixFaultyOxygenCycles(model)

%%

model=changeRxnBounds(model,rxnslb,0,'l');
model=changeRxnBounds(model,rxnsUb,0,'u');
model=changeRxnBounds(model,rxnboth,0,'b');
[taskReport, essentialReactons]=checkTasks(model,'Tasks_Oxygen.xlsx',true,'getEssential',true);
optimizeCbModel(model)
model=changeRxnBounds(model,'EXC_BOTH_C00007_e',-10,'l');
optimizeCbModel(model)

%%

model=changeRxnBounds(model,model.rxns(find(contains(model.rxns,'EXC'))),0,'l');
for i=1:numel(EXCMinimal2)
    f=find(ismember(model.rxns,EXCMinimal2{i}));
    model.lb(f)=lbM9VitaminConstrained(i);
end
model=changeRxnBounds(model,'EXC_BOTH_C00007_e',0,'l');
optimizeCbModel(model)
model=changeRxnBounds(model,'EXC_BOTH_C00007_e',-10,'l');
optimizeCbModel(model)
lur=model;

%%

model=changeRxnBounds(model,rxnslb,0,'l');

%%

model=changeRxnBounds(model,'R09077',0,'l');

%%

Models = {'bbet', 'buol', 'cauj', 'cohm', ...
         'cpi', 'cuvk', 'cxy', 'dri', 'flk', ...
         'lgu', 'lur', 'mgk', 'mip', 'mlot', ...
         'pmor', 'pscf', 'pzu', 'racd', ...
         'rfa', 'tro', 'vpe'};

%%

for i=1:numel(Models)
    eval(['currentModel = ' Models{i} ';']);
%     currentModel=changeRxnBounds(currentModel,currentModel.rxns(find(contains(currentModel.rxns,'EXC'))),0,'l');
%     for j=1:numel(EXC)
%         f=find(ismember(currentModel.rxns,EXC{j}));
%         currentModel.lb(f)=lbPTYGVitaminConstrained(j);
%     end
% %     currentModel=changeRxnBounds(currentModel,'EXC_BOTH_C00007_e',0,'l');
%     for j=1:numel(EXCMinimal)
%         f=find(ismember(currentModel.rxns,EXCMinimal2{j}));
%         currentModel.lb(f)=lbM92VitaminConstrained(j);
%     end
    yieldFBA{i,1} = currentModel.id;
    yieldFBA{i,2} = optimizeCbModel(currentModel).f;
end

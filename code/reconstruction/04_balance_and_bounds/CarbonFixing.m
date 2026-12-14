model=tro;
model=changeRxnBounds(model,model.rxns(find(contains(model.rxns,'EXC'))),0,'l');
model=changeRxnBounds(model,CarbonFixationTest,-20,'l');
optimizeCbModel(model)

%%

model=FixFaultyCarbonFixation(model)

%%

model=changeRxnBounds(model,model.rxns(find(contains(model.rxns,'EXC'))),0,'l');
model=changeRxnBounds(model,CarbonFixationTest,-20,'l');
optimizeCbModel(model)

%%

model=changeRxnBounds(model,model.rxns(find(contains(model.rxns,'EXC'))),0,'l');
for i=1:numel(EXC)
    f=find(ismember(model.rxns,EXC{i}));
    model.lb(f)=lbPTYGVitaminConstrained(i);
end
optimizeCbModel(model)
model=changeRxnBounds(model,'EXC_BOTH_C00007_e',0,'l');
optimizeCbModel(model)

%%

model=changeRxnBounds(model,model.rxns(find(contains(model.rxns,'EXC'))),0,'l');
for i=1:numel(EXCMinimal)
    f=find(ismember(model.rxns,EXCMinimal2{i}));
    model.lb(f)=lbM92VitaminConstrained(i);
end
optimizeCbModel(model)
tro=model;

%%

[taskReport, essentialReactons]=checkTasks(model,'Tasks_Co2.xlsx',true,'getEssential',true);

%%

model=changeRxnBounds(model,'ATPM',0,'l');
obj = find(model.c);
bbbs_m = model.mets(find(model.S(:,find(model.c))<0));
r = length(model.rxns);
model2 = addDemandReaction(model,bbbs_m);
changeCobraSolver('cplexlp','LP');
for i = 1:length(bbbs_m)
    modeli = model2;
modeli.c = zeros(length(modeli.rxns),1);
modeli.c(r+i) = 1;
sol = optimizeCbModel(modeli,'max');
if sol.f < 10^-6
    sol.f = 0;
end
sol_bbb(i,1) = sol.f;
end
open sol_bbb

%%

rxnsUb={};
rxnslb={};

%%

model=tro;
% model=changeRxnBounds(model,'R00344',0,'l');
model=changeRxnBounds(model,rxnslb,0,'l');
model=changeRxnBounds(model,rxnsUb,0,'u');
model=changeRxnBounds(model,model.rxns(find(contains(model.rxns,'EXC'))),0,'l');
model=changeRxnBounds(model,CarbonFixationTest,-20,'l');
optimizeCbModel(model)

%%

model=changeRxnBounds(model,'ATPM',0,'l');
[taskReport, essentialReactons]=checkTasks(model,'Tasks_Co2.xlsx',...
    true,'getEssential',true);

%%

model=changeRxnBounds(model,model.rxns(find(contains(model.rxns,'EXC'))),0,'l');
for i=1:numel(EXCMinimal)
    f=find(ismember(model.rxns,EXCMinimal{i}));
    model.lb(f)=lbM9VitaminConstrained(i);
end
optimizeCbModel(model)

%%

tro=model;

%%

model=changeRxnBounds(model,model.rxns(find(contains(model.rxns,'EXC'))),0,'l');
for i=1:numel(EXC)
    f=find(ismember(model.rxns,EXC{i}));
    model.lb(f)=lbPTYGVitaminConstrained(i);
end
model=changeRxnBounds(model,'EXC_BOTH_C00007_e',0,'l');
optimizeCbModel(model)
model=changeRxnBounds(model,'EXC_BOTH_C00007_e',-10,'l');
optimizeCbModel(model)
% delete 'Oxygen containing reactions modified.xlsx'
model=FixFaultyOxygenCycles(model)

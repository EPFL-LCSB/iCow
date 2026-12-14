model=iCow;
% model=changeRxnBounds(model,rxnslb,-100,'l');
% model=changeRxnBounds(model,rxnsUb,100,'u');
% model=changeRxnBounds(model,imbalanced,-100,'l');
% model=changeRxnBounds(model,imbalanced,100,'u');
obj = find(model.c);
bbbs_m = model.mets(find(model.S(:,find(model.c))<0));
r = length(model.rxns);
model = addDemandReaction(model,bbbs_m);
changeCobraSolver('cplexlp','LP');
for i = 1:length(bbbs_m)
    modeli = model;
modeli.c = zeros(length(modeli.rxns),1);
modeli.c(r+i) = 1;
sol = optimizeCbModel(modeli,'max');
if sol.f < 10^-6
    sol.f = 0;
end
sol_bbb(i,1) = sol.f;
end
problematic_BBBs = bbbs_m(sol_bbb == 0); %extracting the non-produced BBB

%%

%load('GEM_Recon3_thermocurated_redHUMAN.mat')
DBmodel=recon;
sourceModel=iCow;
sourceModel.c(find(sourceModel.c))=0;
p=find(ismember(sourceModel.rxns,'FCLTc'));
sourceModel.c(p)=1;
flagTFA = 0;
thermo_data ={}; %thermoData_Recon3; %{} if no thermo
problematic_BBBs = bbbs_m(sol_bbb == 0); %extracting the non-produced BBB
rxnID = strcat('DM_',problematic_BBBs);


%%

DBmodel=removeRxns(DBmodel,DBmodel.rxns(find(contains(DBmodel.rxns,'sink_'))));
DBmodel=removeRxns(DBmodel,DBmodel.rxns(find(contains(DBmodel.rxns,'DM_'))));



%%


addpath(genpath(getenv('NICEGAME_ROOT')));

addpath(genpath(getenv('MATTFA_ROOT')))%adding matTFA to matlab, i already
changeCobraSolver('cplex_direct');
addpath(genpath(getenv('CURATION_HELPERS_ROOT')));

%%

changeCobraSolver('cplex_direct','LP');
sourceModel=changeRxnBounds(sourceModel,{'ALCD19y','R02110'},-100,'l')
sourceModel=changeRxnBounds(sourceModel,{'ALCD19y','R02110'},100,'u')
% merge model with DB
[GFmodel, conflict] = PrepareForGapFilling(sourceModel, {DBmodel},'', 0,flagTFA,{},[],thermo_data);

%%

%Gapfilling for Biomass itself
GFmodeli = prep_GF_BBB(GFmodel,sourceModel);
NumAlt = 20;
tagMin = 1; % solutions of min size
tagMinP1 = 1; % solutions of min +1 size
tagSave = 1;
time = 600;
filename = 'Biomass';
indUSE = GFmodeli.indUSE;
mingrRate = 0.1; % force growth rate if you want to gap-fill for each bbb then mingrRate = 0
rxnsToCheck = {};

% make gapfilling
[ActRxns, GFSumRes, DPsAll] = gapFilling(GFmodeli,indUSE,NumAlt,mingrRate,rxnsToCheck,tagMin,time,filename);
save(strcat('./',filename,'_GF_new.mat'),'resultStat','ActRxns','DPsAll')

%%

x=ActRxns{1};
rxns=x{1,1};
for i=2:size(x,1);
    rxns=[rxns;append('Alt',' ',int2str(i));x{i,1}]
end
Formulas=x{1,2};
for i=2:size(x,1);
    Formulas=[Formulas;append('Alt',' ',int2str(i));x{i,2}]
end
Name=x{1,3};
for i=2:size(x,1);
    Name=[Name;append('Alt',' ',int2str(i));x{i,3}]
end
rev=x{1,4};
for i=2:size(x,1);
    rev=[rev;9999;x{i,4}];
end
rxnsEC = erase(erase(rxns, '_cauj_merged'), '_c');
EC = cell(numel(rxnsEC), 1);
for i = 1:numel(rxnsEC)
    f = find(ismember(DBmodel.rxns, rxnsEC{i}));
    if ~isempty(f)
        EC(i,1) = DBmodel.rxnECNumbers(f);
    else
        EC(i,1) = {'Alt'};
    end
end
for i = 1:numel(rxnsEC)
    f = find(ismember(DBmodel.rxns, rxnsEC{i}));
    if ~isempty(f)
        grRules(i,1) = DBmodel.grRules(f);
    else
        grRules(i,1) = {'Alt'};
    end
end
EC=erase(EC,'ec-code/');
rev=num2cell(rev);
Full = [rxns, Formulas, Name,EC,rev,grRules];
writecell(Full,'GapFillingSolutionsBiomass.xlsx')

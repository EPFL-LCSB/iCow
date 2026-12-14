load("C02FixationTest.mat")
%Remove the common culprit (Unbalanced) reactions
f=find(ismember(iCow.rxns,CulpritRxns));
iCow.lb(f)=0;
iCow.ub(f)=0;
f=find(ismember(iCow.rxns,InorgCulprit));
iCow.lb(f)=0;
iCow.ub(f)=0;

%%

model=iCow;
f=find(contains(model.rxns,'EX_'));
model.lb(f)=0;
% f=find(contains(iCow.rxns,Inorganics(24)));
% iCow.lb(f)=-20;
% iCow.ub(f)=50;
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
sol_bbb_NoEXC(i,1) = sol.f;
end

%%

model=iCow;
f=find(contains(model.rxns,'EX_'));
model.lb(f)=0;
f=find(contains(model.rxns,inorganics));
model.lb(f)=-20;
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
sol_bbb_InorgOnly(i,1) = sol.f;
end

%%

rxnslb={};
rxnsUb={};

%%

model=iCow;

f=find(contains(model.rxns,'EX_'));
model.lb(f)=0;
f=find(contains(model.rxns,inorganics));
model.lb(f)=-20;
model=changeRxnBounds(model,rxnslb,0,'b');
model=changeRxnBounds(model,rxnsUb,0,'u');
setRavenSolver('gurobi')
[taskReport, essentialReactons]=checkTasks(model,'Tasks.xlsx',true,'getEssential',true);
f=find(contains(model.rxns,'EX_'));
model.lb(f)=0;
f=find(contains(model.rxns,EXC));
model.lb(f)=-20;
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

iCow=FixFaultyOxygenCycles(iCow);

%%

% f = find(contains(model.rxns,'EX_o2_e'));
% model.lb(f) = -20;

%%

model=iCow;
f=find(contains(model.rxns,'EX_'));
model.lb(f)=0;
f=find(ismember(model.rxns,inorganics));
model.lb(f)=-20;
model=FixFaultyCarbonFixation(model);

%%

model=iCow;

f=find(contains(model.rxns,'EX_'));
model.lb(f)=0;
f=find(ismember(model.rxns,inorganics));
model.lb(f)=-20;
model=changeRxnBounds(model,rxnslb,0,'l');
model=changeRxnBounds(model,rxnsUb,0,'u');
setRavenSolver('gurobi')
[taskReport, essentialReactons]=checkTasks(model,'Tasks_Co2.xlsx',true,'getEssential',true);

%%

model=iCow;
f=find(contains(model.rxns,'EX_'));
model.lb(f)=0;
f=find(ismember(model.rxns,EXC));
model.lb(f)=-20;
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

[massImbalance, imBalancedMass, imBalancedCharge, imBalancedRxnBool, elements, missingFormulaeBool, balancedMetBool] = checkMassChargeBalance(iCow)
[dE ,E, missingFormulaeBool] = checkBalance(iCow,'C')
results = verifyModel(iCow)

%%

iCow=changeRxnBounds(iCow,filteredImbalanced,0,'b');

%%

% Initialize the model
model=iCow;
% model=changeRxnBounds(model,rxnslb2,100,'u');
model=changeRxnBounds(model,model.rxns(find(contains(model.rxns,'EX_'))),0,'l');
f=find(ismember(model.rxns,inorganics));
model.lb(f)=-20;
% Deactivate all reactions initially by setting their lower and upper bounds to zero
% Lists to store essential and non-essential reactions
essentialReactions = {};
nonEssentialReactions = {};
model=changeRxnBounds(model,rxnslb,0,'b');

% Loop through each reaction in the list
for i = 1:length(rxnslb)
    % Get the current reaction to process
    reaction = rxnslb{i};
    
    % Find the index of the reaction in the model
    idx = find(ismember(iCow.rxns, reaction));
    
    % If the reaction is found in the model
    if ~isempty(idx)
        % Backup the original bounds (if needed later)
        original_lb = iCow.lb(idx);
        original_ub = iCow.ub(idx);
        % Temporarily reactivate the current reaction to test its essentiality
        model.lb(idx) = original_lb;
        model.ub(idx) = original_ub;
        
        % Run the checkTasks function to determine essentiality
        [taskReport, essentialReactons] = checkTasks(model, 'Tasks_Co2.xlsx', true, 'getEssential', true);
        
        % Check the taskReport result
        if taskReport.ok == 1
            % If the reaction is essential, restore the bounds and add to the essential list
            essentialReactions{end + 1} = reaction;
            model.lb(idx) = 0;
            model.ub(idx) = 0;
            fprintf('Reaction %s is essential and has been restored.\n', reaction);
        else
            % If the reaction is not essential, add to the non-essential list
            nonEssentialReactions{end + 1} = reaction;
            % Deactivate the reaction by setting bounds to zero

            fprintf('Reaction %s is not essential and remains deactivated.\n', reaction);
        end
    else
        fprintf('Reaction %s not found in the model.\n', reaction);
    end
end

% Output the final lists of essential and non-essential reactions
fprintf('Essential Reactions:\n');
disp(essentialReactions);

fprintf('Non-Essential Reactions:\n');
disp(nonEssentialReactions);

%%

% Initialize the model
model=iCow;
% model=changeRxnBounds(model,rxnslb2,100,'u');
model=changeRxnBounds(model,model.rxns(find(contains(model.rxns,'EX_'))),0,'l');
f=find(ismember(model.rxns,inorganics));
model.lb(f)=-20;
% Deactivate all reactions initially by setting their lower and upper bounds to zero
% Lists to store essential and non-essential reactions
rxnslb2 = {};
nonrxnslb2 = {};
model=changeRxnBounds(model,rxnslb,0,'l');
model=changeRxnBounds(model,rxnsUb,0,'u');

% Loop through each reaction in the list
for i = 1:length(rxnsUb)
    % Get the current reaction to process
    reaction = rxnsUb{i};
    
    % Find the index of the reaction in the model
    idx = find(ismember(iCow.rxns, reaction));
    
    % If the reaction is found in the model
    if ~isempty(idx)
        % Backup the original bounds (if needed later)
        original_ub = iCow.ub(idx);
        original_lb = iCow.lb(idx);
        % Temporarily reactivate the current reaction to test its essentiality
        model.ub(idx) = original_ub;
        
        % Run the checkTasks function to determine essentiality
        [taskReport, essentialReactons] = checkTasks(model, 'Tasks_Co2.xlsx', true, 'getEssential', true);
        
        % Check the taskReport result
        if taskReport.ok == 1
            % If the reaction is essential, restore the bounds and add to the essential list
            rxnslb2{end + 1} = reaction;
            model.lb(idx) = original_lb;
            model.ub(idx) = 0;
            fprintf('Reaction %s is essential and has been restored.\n', reaction);
        else
            % If the reaction is not essential, add to the non-essential list
            nonrxnslb2{end + 1} = reaction;
            model.lb(idx) = 0;

            % Deactivate the reaction by setting bounds to zero

            fprintf('Reaction %s is not essential and remains deactivated.\n', reaction);
        end
    else
        fprintf('Reaction %s not found in the model.\n', reaction);
    end
end

% Output the final lists of essential and non-essential reactions
fprintf('Essential Reactions:\n');
disp(rxnslb2);

fprintf('Non-Essential Reactions:\n');
disp(nonrxnslb2);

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
iCow.lb(iCow.lb==-1000)=-100;
iCow.ub(iCow.ub==1000)=100;

%%

model=iCow;
% model=changeRxnBounds(model,rxnslb2,100,'u');
model=changeRxnBounds(model,model.rxns(find(contains(model.rxns,'EX_'))),0,'l');
f=find(ismember(model.rxns,inorganics));
model.lb(f)=-20;
% model=changeRxnBounds(model,CarbonFixationTest,-20,'l');
model=changeRxnBounds(model,rxnslb,0,'l');
model=changeRxnBounds(model,rxnsUb,0,'u');
optimizeCbModel(model)
[taskReport, taskStructure]=checkTasks(model,'Tasks.xlsx',true,'getEssential',true);
model=changeRxnBounds(model,model.rxns(find(contains(model.rxns,'EX_'))),0,'l');
for i=1:numel(EXC)
    f=find(ismember(model.rxns,EXC{i}));
    model.lb(f)=-20;
%       model.lb(f)=-20;
end
optimizeCbModel(model)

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
for i = 115:length(rxnslb)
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
        [taskReport, essentialReactons] = checkTasks(model, 'Tasks.xlsx', true, 'getEssential', true);
        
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
        % Temporarily reactivate the current reaction to test its essentiality
        model.ub(idx) = original_ub;
        
        % Run the checkTasks function to determine essentiality
        [taskReport, essentialReactons] = checkTasks(model, 'Tasks.xlsx', true, 'getEssential', true);
        
        % Check the taskReport result
        if taskReport.ok == 1
            % If the reaction is essential, restore the bounds and add to the essential list
            rxnslb2{end + 1} = reaction;
            model.lb(idx) = 0;
            model.ub(idx) = 0;
            fprintf('Reaction %s is essential and has been restored.\n', reaction);
        else
            % If the reaction is not essential, add to the non-essential list
            nonrxnslb2{end + 1} = reaction;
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


%%

model=changeRxnBounds(model,model.rxns(find(contains(model.rxns,'EXC'))),0,'l');
for i=1:numel(EXC)
    f=find(ismember(model.rxns,EXC{i}));
    model.lb(f)=lbPTYGVitaminConstrained(i);
end
optimizeCbModel(model)

%%

model=iCow;
model=changeRxnBounds(model,model.rxns(find(contains(model.rxns,'EXC'))),0,'l');
optimizeCbModel(model)
f=find(ismember(model.rxns,Inorganics));
model.lb(f)=-20;
optimizeCbModel(model)

%%

rxnslb={};
rxnsUb={};

Models = {'bbet', 'buol', 'cauj', 'cohm', ...
             'cpi', 'cuvk', 'cxy', 'dri', 'flk', ...
             'lgu', 'lur', 'mgk', 'mip', 'mlot', ...
             'pmor', 'pscf', 'pzu', 'racd', ...
             'rfa', 'tro', 'vpe'};

%%

taskFile=fullfile('metabolicTasks_VerifyModel.xlsx');
verificationTasks = parseTaskList(taskFile);

%%

% currentModel=changeRxnBounds(currentModel,'ATPM',0,'b');
% currentModel=changeRxnBounds(currentModel,x,0,'b');
% currentModel=changeRxnBounds(currentModel,'R00086',0,'b');
SucessSummary=[];
FailedSummary=[];
for i=1:numel(Models)
    eval(['currentModel = ' Models{i} ';']);
    currentModel.metNames(find(ismember(currentModel.mets,'C00001_e'))) = {'H2O'};
    currentModel.metNames(find(ismember(currentModel.mets,'C00007_e'))) = {'Oxygen'};
    currentModel.metNames(find(ismember(currentModel.mets,'C00011_e'))) = {'CO2'};
    currentModel.metNames(find(ismember(currentModel.mets,'C00080_e'))) = {'H+'};
    currentModel.metNames(find(ismember(currentModel.mets,'C00031_e'))) = {'D-Glucose'};
    currentModel.metNames(find(ismember(currentModel.mets,'C00009_e'))) = {'Orthophosphate'};
    currentModel.metNames(find(ismember(currentModel.mets,'C00222_e'))) = {'3-Oxopropanoate'};
    % currentModel=changeRxnBounds(currentModel,currentModel.rxns(find(contains(vpe.rxns,'EXC'))),0,'l');
    currentModel=changeRxnBounds(currentModel,'ATPM',0,'l');
    currentModel=changeRxnBounds(currentModel,currentModel.rxns(find(contains(currentModel.rxns,'EXC'))),0,'l');
    [verificationTaskReport, essentialRxns, taskStructure, essentialFluxes]=checkTasks(currentModel,[],true,true,true,verificationTasks);
    % verificationTaskReport=checkTasks(currentModel,[],false,true,false,verificationTasks(8));
    f=find(verificationTaskReport.ok);
    SucessSummary{i,1}=currentModel.id;
    SucessSummary{i,2}=length(verificationTasks(f,:));
    f=find(verificationTaskReport.ok==0);
    FailedSummary{i,1}=currentModel.id;
    FailedSummary{i,2}=length(verificationTasks(f,:));
% Rxns1=currentModel.rxns(find(essentialFluxes));
% Ess=currentModel.rxns(find(essentialRxns));
end

%%

for i=1:numel(Models)
    eval(['currentModel = ' Models{i} ';']);
%     currentModel=changeRxnBounds(currentModel,currentModel.rxns(find(contains(currentModel.rxns,'EXC'))),0,'l');
%     for j=1:numel(EXC)
%         f=find(ismember(currentModel.rxns,EXC{j}));
%         currentModel.lb(f)=lbPTYGVitaminConstrained(j);
%     end
    currentModel=changeRxnBounds(currentModel,'EXC_BOTH_C00007_e',0,'l');
%     for j=1:numel(EXCMinimal)
%         f=find(ismember(currentModel.rxns,EXCMinimal2{j}));
%         currentModel.lb(f)=lbM92VitaminConstrained(j);
%     end
    yieldFBA{i,1} = currentModel.id;
    yieldFBA{i,2} = optimizeCbModel(currentModel).f;
end

%%

for i=1:numel(Models)
    eval(['currentModel = ' Models{i} ';']);
    currentModel=FixFaultyOxygenCycles(currentModel)
    % Use try-catch to handle errors gracefully
    try
        movefile('Oxygen containing reactions modified.xlsx', strcat('Oxygen containing reactions modified',currentModel.id,'.xlsx'));
        disp(['File renamed from ', 'Oxygen containing reactions modified.xlsx', ' to ', strcat('Oxygen containing reactions modified',currentModel.id,'.xlsx')]);
    catch
        % If an error occurs (e.g., file not found), display a message and skip the error
        disp(['File not found or error occurred while renaming: ', 'Oxygen containing reactions modified.xlsx']);
    end
    currentModel=changeRxnBounds(currentModel,'EXC_BOTH_C00007_e',0,'l');
    yieldFBA{i,1} = currentModel.id;
    yieldFBA{i,2} = optimizeCbModel(currentModel).f;
    
    currentModel=changeRxnBounds(currentModel,currentModel.rxns(find(contains(currentModel.rxns,'EXC'))),0,'l');    
    for j=1:numel(EXCMinimal)
        f=find(ismember(currentModel.rxns,EXCMinimal{j}));
        currentModel.lb(f)=lbM9VitaminConstrained(j);
    end
    yieldM9{i,1} = currentModel.id;
    yieldM9{i,2} = optimizeCbModel(currentModel).f;
   
    currentModel=changeRxnBounds(currentModel,currentModel.rxns(find(contains(currentModel.rxns,'EXC'))),0,'l');
    for j=1:numel(EXC)
        f=find(ismember(currentModel.rxns,EXC{j}));
        currentModel.lb(f)=lbPTYGVitaminConstrained(j);
    end
    yieldPTYG{i,1} = currentModel.id;
    yieldPTYG{i,2} = optimizeCbModel(currentModel).f;

      assignin('base', Models{i}, currentModel);
      %eval(['save(''./', Models{i}, 'PTYGVitconstrained.mat'', ''', Models{i}, ''');']);
end

%%

for i=1:numel(Models)
    eval(['currentModel = ' Models{i} ';']);
    currentModel=changeRxnBounds(currentModel,currentModel.rxns(find(contains(currentModel.rxns,'EXC'))),0,'l');
    currentModel=changeRxnBounds(currentModel,CarbonFixationTest,-20,'l');
    currentModel.metNames(find(ismember(currentModel.mets,'C00011_e'))) = {'CO2'};
    currentModel=changeRxnBounds(currentModel,'ATPM',0,'l');
    [taskReport, essentialReactons]=checkTasks(currentModel,'Tasks_Co2.xlsx',...
        true,'getEssential',true);
    Co2Fix{i,1} = currentModel.id;
    Co2Fix{i,2} = taskReport.ok;
end

%%

[Ematrix.elements]=computeElementalMatrix(bbet)

%%

% Define the stoichiometric and element matrices (replace with actual data)
S = bbet.S;
elementMatrix = Ematrix.elements % compute or load the element matrix

% Check if reaction 10 is balanced
isBalanced = checkReactionBalance(S, elementMatrix, find(ismember(bbet.rxns,RxnsRemove)));
disp('Is the reaction balanced?');
isBalanced=transpose(isBalanced)

%%

[massImbalance, imBalancedMass, imBalancedCharge, imBalancedRxnBool, elements, missingFormulaeBool, balancedMetBool] = checkMassChargeBalance(bbet)
 

%%

% model=changeRxnBounds(model,RxnsRemove,0,'b');
model=lgu;
model=changeRxnBounds(model,model.rxns(find(contains(lgu.rxns,'EXC'))),0,'l'); 
setRavenSolver('gurobi')
[taskReport, essentialReactons, taskStructure,essentialFluxes]=checkTasks(model,'Tasks_BBB.xlsx',true,'getEssential',true);

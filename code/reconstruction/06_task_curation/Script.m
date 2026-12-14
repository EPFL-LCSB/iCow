for i = 1:numel(rxns)
    Id = char(rxns(i));
    f=find(ismember(recon.rxns,Id));
    Formula=printRxnFormula(recon,Id);
    reaction_formula = char(Formula);
    name=recon.rxnNames(find(ismember(recon.rxns,Id)));
    reaction_name = char(name);
    EC=recon.rxnECNumbers(f);
    lbx=recon.lb(f);
    ubx=recon.ub(f);
    subs=recon.subSystems(f);
    revx=recon.rev(f);
    stoichx=cell2mat(extract_stoichiometries(Formula));
    % Add the exchange reaction to the DBmodel
    iCow = addReaction(iCow,Id, 'reactionFormula', reaction_formula,...
        'reversible', revx, 'lowerBound', 0, 'upperBound', 0,...
        'subSystem', subs, 'reactionName', reaction_name, ...
        'stoichCoeffList',stoichx);
%     f=find(ismember(iCow.rxns,Id));
%     iCow.rxnECNumbers(f)=EC;
end

%%

model=iCow;
% f=find(contains(model.rxns,'EX_'));
% model.lb(f)=0;
% model=changeRxnBounds(model,'ATPM',0,'l');
% model=changeRxnBounds(model,rxns,0,'u');
verificationTaskReport=checkTasks(model,[],false,true,false,verificationTasks);
find(verificationTaskReport.ok);
Sucess=verificationTasks(ans,:);
find(verificationTaskReport.ok==0);
Failed=verificationTasks(ans,:);

%%

iCow=changeRxnBounds(iCow,rxns,0,'u');

%%

% Initialize the model
model=iCow;
% model=changeRxnBounds(model,rxnslb2,100,'u');
model=changeRxnBounds(model,model.rxns(find(contains(model.rxns,'EX_'))),0,'l');
model=changeRxnBounds(model,'ATPM',0,'l');
% Deactivate all reactions initially by setting their lower and upper bounds to zero
% Lists to store essential and non-essential reactions
essentialReactions = {};
nonEssentialReactions = {};
model=changeRxnBounds(model,rxns,0,'b');

% Loop through each reaction in the list
for i = 1:length(rxns)
    % Get the current reaction to process
    reaction = rxns{i};
    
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
        verificationTaskReport=checkTasks(model,[],false,true,false,verificationTasks(2));
        
        % Check the taskReport result
        if verificationTaskReport.ok == 1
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

model=recon;
verificationTaskReport=checkTasks(model,[],false,true,false,verificationTasks);
find(verificationTaskReport.ok);
SucessRecon=verificationTasks(ans,:);
find(verificationTaskReport.ok==0);
FailedRecon=verificationTasks(ans,:);

%%

find(contains(iCow.metNames,"Cytidine-5'-DIphosphate"))
iCow.metNames(ans)={'Cytidine-5-Diphosphate'}
find(contains(iCow.metNames,"Uridine-5'-TrIphosphate"))
iCow.metNames(ans)={'Uridine-5-Triphosphate'}
find(contains(iCow.metNames,"Cytidine-5'-Triphosphate"))
iCow.metNames(ans)={'Cytidine-5-Triphosphate'}
find(contains(iCow.metNames,'yvite'))
iCow.metNames(ans)={'(+)-Gama-Tocopherol'}
find(contains(iCow.metNames,'aqcobal'))
iCow.metNames(ans)={'Aquacob(III)Alamin'}
find(contains(iCow.metNames,'pydxn_e'))
iCow.metNames(ans)={'Pyridoxine'}
find(ismember(iCow.metNames,'clpn_c'))
iCow.metNames(ans)={'Cardiolipin'}
find(ismember(iCow.metNames,'clpn_hs_c'))
iCow.metNames(ans)={'Cardiolipin'}
find(contains(iCow.mets,'txa2'))
iCow.metNames(ans)={'Thromboxane A2'}

%%

model=recon;
verificationTaskReport=checkTasks(model,[],false,true,false,verificationTasks(144));
find(verificationTaskReport.ok);
Sucess=verificationTasks(ans,:);
find(verificationTaskReport.ok==0);
Failed=verificationTasks(ans,:);

%%

model=recon;
[verificationTaskReport, essentialRxns, taskStructure, essentialFluxes]=checkTasks(model,[],true,true,true,verificationTasks(144));
find(verificationTaskReport.ok);
Sucess=verificationTasks(ans,:);
find(verificationTaskReport.ok==0);
Failed=verificationTasks(ans,:);
Rxns1=recon.rxns(find(essentialFluxes))
% rxns=setdiff(Rxns1,iCow.rxns);


%%

load('iCowV20.mat');
for i = 1:numel(rxns)
    Id = char(rxns(i));
    f=find(ismember(recon.rxns,Id));
    Formula=printRxnFormula(recon,Id);
    reaction_formula = char(Formula);
    name=recon.rxnNames(find(ismember(recon.rxns,Id)));
    reaction_name = char(name);
    EC=recon.rxnECNumbers(f);
    lbx=recon.lb(f);
    ubx=recon.ub(f);
    subs=recon.subSystems(f);
    revx=recon.rev(f);
    stoichx=cell2mat(extract_stoichiometries(Formula));
    % Add the exchange reaction to the DBmodel
    iCow = addReaction(iCow,Id, 'reactionFormula', reaction_formula,...
        'reversible', revx, 'lowerBound', lbx, 'upperBound', ubx,...
        'subSystem', subs, 'reactionName', reaction_name, ...
        'stoichCoeffList',stoichx);
%     f=find(ismember(iCow.rxns,Id));
%     iCow.rxnECNumbers(f)=EC;
end
model=iCow;
verificationTaskReport=checkTasks(model,[],false,true,false,verificationTasks(144));
find(verificationTaskReport.ok);
Sucess=verificationTasks(ans,:);
find(verificationTaskReport.ok==0);
Failed=verificationTasks(ans,:);
open verificationTaskReport

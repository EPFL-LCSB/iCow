filename = 'universal_model.json';
text = fileread(filename);
data = jsondecode(text);

%%

% Convert structure to a table
data_table = struct2table(data.reactions);

%%

vars = data_table.Properties.VariableNames;
for i = 1:numel(vars)
    if iscell(data_table.(vars{i}))
        data_table.(vars{i}) = cellfun(@nestedCell2Str, data_table.(vars{i}), 'UniformOutput', false);
    end
end

%%

% Write table to an Excel file
output_excel_file = 'BiGGUniversalRxns.xlsx';
writetable(data_table, output_excel_file);

%%

% Regular expression to find the KEGG Reaction ID
regex_pattern = '{KEGG Reaction, http://identifiers.org/kegg.reaction/(R\d+)}';

% Extract KEGG Reaction IDs and their indices
kegg_reaction_ids = cell(size(data_table.annotation));
kegg_reaction_indices = [];

for i = 1:numel(data_table.annotation)
    match = regexp(data_table.annotation{i}, regex_pattern, 'tokens');
    if ~isempty(match)
        kegg_reaction_ids{i} = match{1}{1};
        kegg_reaction_indices = [kegg_reaction_indices, i];
    end
end
Ind=transpose(kegg_reaction_indices);

%%

HasKEGG=data_table(Ind,:);

%%

KEGGRXns=kegg_reaction_ids(Ind);

%%

load("CowGEM.mat")

%%

f=find(ismember(KEGGRXns,iCow.rxns));

%%

KEGGRxnsPresent=KEGGRXns(f);
IndKeggPresent=Ind(f);
Kegg2BiggPresent=data_table(IndKeggPresent,:);

%%

AlreadyPresentIND=find(ismember(Kegg2BiggPresent.id,draftModelStrict.rxns));

%%

Kegg2BiggPresent(AlreadyPresentIND,:)=[];
KEGGRxnsAlreadyPresent=KEGGRxnsPresent;
KEGGRxnsAlreadyPresent(AlreadyPresentIND,:)=[];

%%

remove=find(contains(Kegg2BiggPresent.name,{'chloroplast','flagellar'}));
Kegg2BiggPresent(remove,:)=[];
KEGGRxnsAlreadyPresent(remove,:)=[];

%%

Kegg2BiggPresent.id=erase(Kegg2BiggPresent.id,'_cho');

%%

data = Kegg2BiggPresent{:,8};

% Initialize an empty cell array to store extracted EC numbers for each row
ec_numbers = cell(size(data));

% Iterate through the data and extract EC numbers using a regular expression
for i = 1:numel(data)
    match = regexp(data{i}, 'http://identifiers.org/ec-code/([\d\.-]+)', 'tokens');
    ec_numbers_row = {};
    if ~isempty(match)
        for j = 1:numel(match)
            ec_numbers_row{end+1} = match{j}{1};
        end
    end
    % Concatenate the EC numbers for the current row with a semicolon separator
    ec_numbers{i} = strjoin(ec_numbers_row, ';');
end

%%

data = Kegg2BiggPresent{:,8};

% Initialize an empty cell array to store extracted EC numbers for each row
KEGGIDs = cell(size(data));

% Iterate through the data and extract EC numbers using a regular expression
for i = 1:numel(data)
    match = regexp(data{i}, 'http://identifiers.org/kegg.reaction/(R\d+)', 'tokens');
    Kegg_row = {};
    if ~isempty(match)
        for j = 1:numel(match)
            Kegg_row{end+1} = match{j}{1};
        end
    end
    % Concatenate the EC numbers for the current row with a semicolon separator
    KEGGIDs{i} = strjoin(Kegg_row, ';');
end

%%

% Initialize an empty cell array to store the formulas
all_formulas = {};
% Iterate through each row in the table
for i = 1:numel(Kegg2BiggPresent.metabolites)
    % Get the metabolite structure array for the current row
    metaboliteStruct = Kegg2BiggPresent.metabolites{i};
    
    % Get the field names and values of the structure
    fields = fieldnames(metaboliteStruct);
    values = struct2array(metaboliteStruct);
    
    % Initialize empty cell arrays for reactants and products
    reactants = {};
    products = {};
    
    % Iterate through each field and value
    for j = 1:numel(fields)
        field = fields{j};
        value = values(j);
        
        % Create the stoichiometric term based on the value
        if abs(value) == 1
            term = sprintf('%s', field);
        else
            term = sprintf('%d %s', abs(value), field);
        end
        
        % Add the term to either reactants or products depending on the stoichiometry value
        if value < 0
            reactants{end+1} = term;
        else
            products{end+1} = term;
        end
    end
    
    % Combine reactants and products with plus signs
    reactants_str = strjoin(reactants, ' + ');
    products_str = strjoin(products, ' + ');
    
    % Create the formula by combining reactants and products
    formula = sprintf('%s -> %s', reactants_str, products_str);
    
    % Store the formula in the cell array
    all_formulas{i} = formula;
end


all_formulas=transpose(all_formulas);

%%

all_formulas=erase(all_formulas,'_cho');
all_formulas=strrep(all_formulas,'_h','_c');

%%

[all_formulasUnique,ia]=unique(all_formulas);

%%

Kegg2BiggPresentUnique=Kegg2BiggPresent(ia,:);
KEGGIDs=KEGGIDs(ia);

%%

KEGGIDs=erase(KEGGIDs,';R06104');
KEGGIDs=erase(KEGGIDs,';R06141');
KEGGIDs=erase(KEGGIDs,'R00132');
KEGGIDs=erase(KEGGIDs,';R06275');
KEGGIDs=erase(KEGGIDs,';R06122');
KEGGIDs=erase(KEGGIDs,';R06142');
KEGGIDs=erase(KEGGIDs,';R06098');
KEGGIDs=erase(KEGGIDs,';R06070');
KEGGIDs=erase(KEGGIDs,';R06152');
KEGGIDs=erase(KEGGIDs,';R06088');
KEGGIDs=erase(KEGGIDs,';R06087');
KEGGIDs=erase(KEGGIDs,';R06087');
KEGGIDs=erase(KEGGIDs,';R00223');
KEGGIDs=erase(KEGGIDs,';R06103');
KEGGIDs=erase(KEGGIDs,';R06093');
KEGGIDs=erase(KEGGIDs,';R06091');

%%

clear EC grRules subSystem
for i=1:numel(KEGGIDs)
    f=find(ismember(iCow.rxns,KEGGIDs(i)));
    EC(i,1)=iCow.eccodes(f);
    grRules(i,1)=iCow.grRules(f);
    subSystem(i,1)=iCow.subSystems(f);
end

%%

% Initialize an empty cell array to store the formulas
all_formulas = {};
% Iterate through each row in the table
for i = 1:numel(Kegg2BiggPresentUnique.metabolites)
    % Get the metabolite structure array for the current row
    metaboliteStruct = Kegg2BiggPresentUnique.metabolites{i};
    
    % Get the field names and values of the structure
    fields = fieldnames(metaboliteStruct);
    values = struct2array(metaboliteStruct);
    
    % Initialize empty cell arrays for reactants and products
    reactants = {};
    products = {};
    
    % Iterate through each field and value
    for j = 1:numel(fields)
        field = fields{j};
        value = values(j);
        
        % Create the stoichiometric term based on the value
        if abs(value) == 1
            term = sprintf('%s', field);
        else
            term = sprintf('%d %s', abs(value), field);
        end
        
        % Add the term to either reactants or products depending on the stoichiometry value
        if value < 0
            reactants{end+1} = term;
        else
            products{end+1} = term;
        end
    end
    
    % Combine reactants and products with plus signs
    reactants_str = strjoin(reactants, ' + ');
    products_str = strjoin(products, ' + ');
    
    % Create the formula by combining reactants and products
    formula = sprintf('%s -> %s', reactants_str, products_str);
    
    % Store the formula in the cell array
    all_formulas{i} = formula;
end


all_formulasFinal=transpose(all_formulas);

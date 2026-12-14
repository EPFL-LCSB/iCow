function prepare_template(inputModelFile, studyInputs, outputFile)
% Apply the historical reaction-level GPR remapping to the source template.
loaded = load(inputModelFile);
vars = fieldnames(loaded);
match = cellfun(@(k) isstruct(loaded.(k)) && isfield(loaded.(k),'rxns'), vars);
assert(nnz(match)==1, 'Input must contain one COBRA-compatible model struct.');
recon = loaded.(vars{match});
gpr = readtable(fullfile(studyInputs,'brown_swiss','template_gprs.tsv'),'FileType','text','Delimiter','\t','TextType','string');
[found,ix] = ismember(string(recon.rxns),gpr.reaction);
assert(all(found) && numel(recon.rxns)==height(gpr) && numel(unique(ix))==height(gpr),'Reaction inventory differs from the study template.');
recon.grRules = cellstr(fillmissing(gpr.refseq_rule(ix),'constant',""));
save(outputFile,'recon');
end

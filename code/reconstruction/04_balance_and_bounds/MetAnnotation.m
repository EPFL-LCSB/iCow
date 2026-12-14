mets=iCow.mets;
mets=erase(mets,strcat('_',iCow.comps));

%%

annot = fetch_ModelSEED_annotations_optimized(mets);

%%

model=iCow
% Only update metNames and metFormulas where they are empty in the model
emptyNamesIdx = cellfun('isempty', model.metFormulas);
model.metFormulas(emptyNamesIdx) = annot.formula(emptyNamesIdx);
% emptyFormulasIdx = cellfun('isempty', model.metFormulas);
% model.metFormulas(emptyFormulasIdx) = annot.formula(emptyFormulasIdx);

%%

mets2={}
formula2={}
f=[];

%%

for i=1:numel(mets2)
  f=find(ismember(mets,mets2{i}));
  model.metFormulas(f)=formula2(i);
end

%%

emptyNamesIdx = cellfun('isempty', model.metCharges);
model.metCharges(emptyNamesIdx) = annot.charge(emptyNamesIdx);

%%

   
% Update the model annotations
    model.seed.compound=erase(annot.ModelSEED,'Not found');
    model.bigg.metabolite=annot.BiGG;
    model.metBioCyc=annot.MetaCyc;
    model.metanetx.chemical=annot.metanetx;
    model.metEcoCyc=annot.EcoCyc
    model.metAbbreviation=erase(annot.abbreviation,'Not found');
    model.metMass=annot.mass;
    model.inchiKey=erase(annot.inchikey,'Not found');
    model.metCharge=annot.charge;
    model.metPka=erase(annot.pka,'Not found');
    model.metPkb=erase(annot.pkb,'Not found');
    model.metAliases=erase(annot.aliases,'Not found');
    model.metSmiles=erase(annot.smiles,'Not found');
    model.kegg.compound=annot.KEGG;
    % Only update metNames and metFormulas where they are empty in the model
    emptyNamesIdx = cellfun('isempty', model.metNames);
    model.metNames(emptyNamesIdx) = annot.name(emptyNamesIdx);
    emptyFormulasIdx = cellfun('isempty', model.metFormulas);
    model.metFormulas(emptyFormulasIdx) = annot.formula(emptyFormulasIdx);

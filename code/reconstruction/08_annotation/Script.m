model=iCow
genes=model.genes

%%

GeneAnnot=fetchGeneAnnotations(genes,'Locus')

%%

iCow.geneEntrezID=GeneIDs;
iCow.geneRefSeqID=GeneAnnot.RefSeq;
iCow.geneUniprotID=GeneAnnot.UniProt;
iCow.geneKEGGID=GeneAnnot.KeggGene;
iCow.geneNCBIProteinID=iCow.genes;
iCow.geneNCBIgi=GeneAnnot.NCBIGI;

%%

reacAnnot=readtable("reaction_info.csv", 'PreserveVariableNames', true);
MetAnnot=readtable("output.csv", 'PreserveVariableNames', true);

%%

f = find(cellfun('isempty', iCow.metFormulas));
iCow.metFormulas(f) = MetAnnot.Formula(f);
f = find(ismember(iCow.metFormulas,'Not found'));
iCow.metFormulas(f) = MetAnnot.Formula(f);

iCow.metCHEBIID=MetAnnot.CHEBI

iCow.metHMDBID=MetAnnot.("Human Metabolome Database")

f = find(cellfun('isempty', iCow.metInChIString));
iCow.metInChIString(f)=MetAnnot.("InChI String")(f)


iCow.metKEGGID=MetAnnot.("KEGG Compound")

% f = find(ismember(iCow.metMass,10000000));
% iCow.metMass(f)=MetAnnot.("Molecular Mass")(f)
% f = find(ismember(iCow.metMass,0));
% iCow.metMass(f)=MetAnnot.("Molecular Mass")(f)

iCow.metPubChemID=MetAnnot.("PubChem CID")
iCow.metSEEDID=MetAnnot.("SEED Compound")
iCow.metSmiles=MetAnnot.SMILES
iCow.metReactomeID=MetAnnot.("Reactome Compound")
iCow.metInChIkey=MetAnnot.("InChI Key")
iCow.metBioCycID=MetAnnot.BioCyc
iCow.metKEGGDrugID=MetAnnot.("KEGG Drug")
iCow.metMetaNetXID=MetAnnot.("MetaNetX (MNX) Chemical")
iCow.metBiGGID=MetAnnot.("Metabolite ID")
iCow.metPubChemID=replace(iCow.metPubChemID,'NaN','')
iCow.metKEGGID=replace(iCow.metKEGGID,'Not found','')
iCow.metSEEDID=replace(iCow.metSEEDID,'Not found','')
iCow.metInChIString=replace(iCow.metInChIString,'Not found','')
iCow.metHMDBID=replace(iCow.metHMDBID,'Not found','')
iCow.metReactomeID=replace(iCow.metReactomeID,'Not found','')
iCow.metMetaNetXID=replace(iCow.metMetaNetXID,'Not found','')
iCow.metBioCycID=replace(iCow.metBioCycID,'Not found','')

%%

iCow.rxnKEGGID=reacAnnot.("KEGG Reaction")
iCow.rxnMetaNetXID=reacAnnot.("MetaNetX (MNX) Equation")
iCow.rxnSEEDID=reacAnnot.("SEED Reaction")
iCow.rxnBiGGID=reacAnnot.("Reaction ID")
iCow.rxnBioCycID=reacAnnot.BioCyc
iCow.rxnRheaID=reacAnnot.RHEA
iCow.rxnReactomeID=reacAnnot.Reactome
iCow.rxnSABIORKID=reacAnnot.SABIORK
iCow.rxnBRENDAID=reacAnnot.("EC Number")


%%

% Initialize a cell array of the same size
cellArray = cell(size(reacAnnot.SABIORK));

% Convert each element to a string, handling NaN separately
for i = 1:numel(reacAnnot.SABIORK)
    if isnan(reacAnnot.SABIORK(i))
        cellArray{i} = 'NaN';  % Convert NaN to string 'NaN'
    else
        cellArray{i} = num2str(reacAnnot.SABIORK(i));  % Convert number to string
    end
end
iCow.rxnSABIORKID=cellArray;

%%

% Initialize a cell array of the same size
cellArray = cell(size(iCow.metPubChemID));

% Convert each element to a string, handling NaN separately
for i = 1:numel(iCow.metPubChemID)
    if isnan(iCow.metPubChemID)
        cellArray{i} = 'NaN';  % Convert NaN to string 'NaN'
    else
        cellArray{i} = num2str(iCow.metPubChemID(i));  % Convert number to string
    end
end
iCow.metPubChemID=cellArray;

%%

iCow.metSBOTerms=repmat({'SBO:0000247'},[length(iCow.mets),1])
iCow.rxnSBOTerms=repmat({'SBO:0000176'},[length(iCow.rxns),1])
EX=find(contains(iCow.rxns,'EX_'));
trans=find(contains(iCow.rxnNames,'Transport'));
trans=find(ismember(iCow.rxns,x));
Biomass=find(iCow.c);
iCow.rxnSBOTerms(EX)={'SBO:0000627'};
iCow.rxnSBOTerms(trans)={'SBO:0000185'};
iCow.rxnSBOTerms(Biomass)={'SBO:0000629'};
iCow.geneSBOTerms=repmat({'SBO:0000243'},[length(iCow.genes),1])

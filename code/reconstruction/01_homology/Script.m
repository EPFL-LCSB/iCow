hsa=getKEGGModelForOrganism('hsa',[],[],[],false,false,false,false);
bta=getKEGGModelForOrganism('bta',[],[],[],false,false,false,false);

%%

[blastStructure,blastReport]=getBlast('iCow','Cow.faa',...
    'hsa','Human.faa')
save("Blast.mat")

%%

[draftModel, hitGenes]=getModelFromHomology(iHuman,blastStructure,'iCow')

%%

iCow=getKEGGModelForOrganism('bta','Cow.faa','euk90_kegg105','KEGG_OUTPUTs/kegg_output',false,false,false,false,10^-50,0.8,0.3,-1,inf,1);
save('CowGEM.mat')

%%

iHuman=getKEGGModelForOrganism('hsa','./Human.faa','euk90_kegg105','KEGG_OUTPUTs/kegg_output2',false,false,false,false,10^-50,0.8,0.3,-1,inf,1);

%%

[draftModel2, hitGenes]=getModelFromHomology(recon,blastStructure,'iCow')

%%

[draftModelStrict, hitGenes2]=getModelFromHomology(recon,blastStructure,'iCow',{},3)

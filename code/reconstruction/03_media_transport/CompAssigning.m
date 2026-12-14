iCow.comps = {'c'; 'e'; 'g'; 'i'; 'l'; 'm'; 'n'; 'r'; 'x'};

f = find(endsWith(iCow.mets, '_c'));
iCow.metComps(f,:) = 1;
iCow.metCompSymbol(f,:) = {'c'};

f = find(endsWith(iCow.mets, '_e'));
iCow.metComps(f,:) = 2;
iCow.metCompSymbol(f,:) = {'e'};

f = find(endsWith(iCow.mets, '_g'));
iCow.metComps(f,:) = 3;
iCow.metCompSymbol(f,:) = {'g'};

f = find(endsWith(iCow.mets, '_i'));
iCow.metComps(f,:) = 4;
iCow.metCompSymbol(f,:) = {'i'};

f = find(endsWith(iCow.mets, '_l'));
iCow.metComps(f,:) = 5;
iCow.metCompSymbol(f,:) = {'l'};

f = find(endsWith(iCow.mets, '_m'));
iCow.metComps(f,:) = 6;
iCow.metCompSymbol(f,:) = {'m'};

f = find(endsWith(iCow.mets, '_n'));
iCow.metComps(f,:) = 7;
iCow.metCompSymbol(f,:) = {'n'};

f = find(endsWith(iCow.mets, '_r'));
iCow.metComps(f,:) = 8;
iCow.metCompSymbol(f,:) = {'r'};

f = find(endsWith(iCow.mets, '_x'));
iCow.metComps(f,:) = 9;
iCow.metCompSymbol(f,:) = {'x'};

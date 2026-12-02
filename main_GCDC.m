clc;
clear;
warning('off');
addpath('CVI',"Pre-treatment","FGCG",genpath('GCDC'),"MSA")

%%%%%%%%%%%%%  Data  %%%%%%%%%%%%%%%%%%%
filename = "100leaves";

X=importdata("data/"+filename+".mat");

data=X.data;
label=X.label;

N=size(data{1},1);
V=length(data);
c=length(unique(label));

%%%%%%%%%%%%%  Graph  %%%%%%%%%%%%%%%%%%
switch filename
    case "3Sources"
        p=0.8;  lambda=1e3;
    case "100leaves"
        p=0.9; lambda=1e4;
    case "MSRC"
        p=0.6; lambda=1e3;
end


data_G=Generate_graph(data,0);

%%%%%%%%%%%%%  FGCG  %%%%%%%%%%%%%%%%%%%

[data_GGC,trans,GGC] = FGCG(data_G,c,p);
M = MSA(GGC);  

%%%%%%%%%%%%%  Clustering  %%%%%%%%%%%%%%%%%%%

[idx,gamma]=GCDC(data_GGC,c,M,lambda,trans);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

[ACC,NMI,ARI,purity]=CVI(idx,label);
fprintf(" ACC=%.4f\n NMI=%.4f\n ARI=%.4f\n Purity=%.4f\n=============\n\",ACC,NMI,ARI,purity);
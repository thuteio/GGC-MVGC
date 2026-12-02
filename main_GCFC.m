clc;
clear;
warning('off');
addpath('CVI',"Pre-treatment","FGCG",genpath('GCFC'),"MSA")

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
        p=0.5;  lambda=1e5; theta=1e-4; beta=1;
    case "100leaves"
        p=0.8; lambda=1e4;theta=1e-2;  beta=1;
    case "MSRC"
        p=1; lambda=1e-1;theta=1e-2;  beta=1;
end


data_G=Generate_graph(data,1);

%%%%%%%%%%%%%  FGCG  %%%%%%%%%%%%%%%%%%%

[data_GGC,trans,GGC] = FGCG(data_G,c,p);

M = MSA(GGC);  

%%%%%%%%%%%%%  Clustering  %%%%%%%%%%%%%%%%%%%

[idx,gamma]=GCFC(data_GGC,c,M,lambda,trans,theta,beta);

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

[ACC,NMI,ARI,purity]=CVI(idx,label);
fprintf(" ACC=%.4f\n NMI=%.4f\n ARI=%.4f\n Purity=%.4f\n=============\n\",ACC,NMI,ARI,purity);
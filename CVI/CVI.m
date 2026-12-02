function [ACCi,NMIi,ARIi,purityi]=CVI(idx,label)
len = size(idx,2);
ACCs = zeros(1,len);
NMIs = zeros(1,len);
ARIs = zeros(1,len);
puritys = zeros(1,len);
for i = 1:len
    idxl = bestMap(label,idx(:,i));
    ACCs(i) = ACC(label,idxl);
    [ARIs(i), NMIs(i), puritys(i)] = cvi3(label, idx(:,i));
end
ACCi = max(ACCs,[],2);
NMIi = max(NMIs,[],2);
ARIi = max(ARIs,[],2);
purityi = max(puritys,[],2);
end

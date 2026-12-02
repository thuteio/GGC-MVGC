function As = knnAGL(data,k)
[N,~]=size(data);
[nid,dis]=knnsearch(data,data,'K',k+2);
dis=dis.^2;
diss=dis(:,end)-dis(:,2:(end-1));
clear dis;
diss=diss./sum(diss,2);
diss(isnan(diss))=0;
nid=nid(:,2:end-1);
rows=repelem(1:N, k);
cols=reshape(nid', 1, []);
vals=reshape(diss', 1, []);
As=sparse(rows,cols,vals,N,N);
As=(As+As')/2;
end
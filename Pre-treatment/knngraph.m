function K = knngraph(data,k,string)
[N,~]=size(data);
[nid,dis]=knnsearch(data,data,'K',k+1);
nid=nid(:,2:end);
dis=dis(:,2:end).^2;
gamma=mean(dis,'all');
dis=exp(-(dis/gamma));


rows=repelem(1:N, k);
cols=reshape(nid', 1, []);
vals=reshape(dis', 1, []);
K=sparse(rows,cols,vals,N,N);

if string=="D"
    K=(K+K')/2;
else 
    K=min(K,K');
end

end
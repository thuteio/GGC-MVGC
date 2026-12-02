function M=msa_main(idxset,f)
V=length(idxset);
M=eye(V);
for i=1:V
    s1 = idxset{i};
    for j=(i+1):V
        s2 = idxset{j};
        m = size(s1,2);
        n = size(s2,2);
        F = zeros(m,n);
        for a = 1:m
            ca = s1(:,a);
            for b = 1:n
                F(a,b) = f(ca, s2(:,b));
            end
        end
        mi = dtw_maxsim(F);
        M(i,j)=mi;
        M(j,i)=mi;
    end
end
end

function [M1, M2, M3] = msa_all(idxset)
V = numel(idxset);
M1 = eye(V);
M2 = eye(V);
M3 = eye(V);

% Precompute the state matrices as double label columns (fast path of cvi3)
for i = 1:V
    s1 = idxset{i};
    if ~isa(s1,'double')
        s1 = double(s1);
    end
    for j = (i+1):V
        s2 = idxset{j};
        if ~isa(s2,'double')
            s2 = double(s2);
        end
        m = size(s1,2);
        n = size(s2,2);
        F1 = zeros(m,n);
        F2 = zeros(m,n);
        F3 = zeros(m,n);
        for a = 1:m
            ca = s1(:,a);
            for b = 1:n
                [F1(a,b), F2(a,b), F3(a,b)] = cvi3(ca, s2(:,b));
            end
        end
        v1 = dtw_maxsim(F1);
        v2 = dtw_maxsim(F2);
        v3 = dtw_maxsim(F3);
        M1(i,j) = v1; M1(j,i) = v1;
        M2(i,j) = v2; M2(j,i) = v2;
        M3(i,j) = v3; M3(j,i) = v3;
    end
end
end

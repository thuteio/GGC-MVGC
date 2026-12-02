function sim = dtw_maxsim(F)
[m, n] = size(F);
if m < 1 || n < 1
    sim = 0;
    return
end
S = zeros(m, n);
P = zeros(m, n);
S(1,1) = F(1,1);
P(1,1) = 1;
for i = 2:m
    S(i,1) = S(i-1,1) + F(i,1);
    P(i,1) = P(i-1,1) + 1;
end
for j = 2:n
    S(1,j) = S(1,j-1) + F(1,j);
    P(1,j) = P(1,j-1) + 1;
end
for i = 2:m
    for j = 2:n
        s1 = S(i-1,j-1);
        s2 = S(i,j-1);
        s3 = S(i-1,j);
        if s1 >= s2 && s1 >= s3          % first maximum, as max([...])
            S(i,j) = s1 + F(i,j);
            P(i,j) = P(i-1,j-1) + 1;
        elseif s2 >= s3
            S(i,j) = s2 + F(i,j);
            P(i,j) = P(i,j-1) + 1;
        else
            S(i,j) = s3 + F(i,j);
            P(i,j) = P(i-1,j) + 1;
        end
    end
end
sim = S(m,n) / P(m,n);
end

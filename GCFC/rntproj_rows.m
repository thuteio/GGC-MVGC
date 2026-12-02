function S = rntproj_rows(T, th, lambda)

a = mean(T,2);
inv = 1 / (1 + lambda);
for it = 1:1e3
    X  = (T + a) * inv;                 
    ft = sum(max(X,0),2) - 1;
    dt = sum(X > 0,2);                 
    dt(dt == 0) = 1e-4;
    anew = a - ft ./ dt;
    if max(abs(anew - a)) <= th
        a = anew;
        break;
    end
    a = anew;
end
S = max((T + a) * inv, 0);
end

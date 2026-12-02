function [ari, nmi, pur] = cvi3(x, y)

x = x(:);
y = y(:);
N = numel(x);
if N <= 1
    ari = 1; nmi = 1; pur = 1; return
end

% ---------------------------------------------------------------
% sparse contingency table
% ---------------------------------------------------------------
fastPath = isfloat(x) && isfloat(y) && all(x > 0) && all(y > 0) ...
    && all(x == fix(x)) && all(y == fix(y)) ...
    && max(x) <= 1e8 && max(y) <= 1e8;
if fastPath
    C = sparse(x, y, 1);
    hi = accumarray(x, 1);          % row sums (true-label clusters)
    hj = accumarray(y, 1);          % column sums (predicted clusters)
else
    [~, ~, ix] = unique(x);
    [~, ~, iy] = unique(y);
    C = sparse(ix, iy, 1);
    hi = accumarray(ix, 1);
    hj = accumarray(iy, 1);
end
[I, J, V] = find(C);
V = full(V);
hj = hj(:);
hi = hi(:);

% ---------------------------------------------------------------
% ARI
% ---------------------------------------------------------------
n2 = N * (N - 1) / 2;
Sa  = sum(V .* (V - 1)) / 2;                        % pairs same in both
SaT = sum(hi .* (hi - 1)) / 2;                     % pairs same in x
SbT = sum(hj .* (hj - 1)) / 2;                     % pairs same in y
E   = SaT * SbT / n2;                              % expected agreement
den = (SaT + SbT) / 2 - E;
if den <= 1e-12
    ari = 1;                                       % degenerate partitions
else
    ari = (Sa - E) / den;
end

% ---------------------------------------------------------------
% NMI  (mi / ((Hx+Hy)/2), same as NMI.m)
% ---------------------------------------------------------------
mi = sum((V / N) .* log((V * N) ./ (hi(I) .* hj(J))));
mi = max(mi, 0);
p1 = hi / N; p1 = p1(p1 > 0);
p2 = hj / N; p2 = p2(p2 > 0);
h1 = -sum(p1 .* log(p1));
h2 = -sum(p2 .* log(p2));
if h1 + h2 <= 0
    nmi = 1;
else
    nmi = mi / ((h1 + h2) / 2);
end

% ---------------------------------------------------------------
% Purity  (for every column cluster, the largest row count)
% ---------------------------------------------------------------
mx = accumarray(J, V, [numel(hj), 1], @max);
pur = sum(mx) / N;
end

function [idx,U,alpha,err]=Ncut_PGD_new(L,D,gamma,U,c,maxiter,sigma,beta)

N = size(U,1);
U = full(U);

% ---- convert legacy tensor inputs to cells/sparse -----------------
if iscell(L)
    V = numel(L);
    Lc = cell(V,1);
    dd = zeros(N,V);
    for v = 1:V
        Lc{v} = sparse(L{v});
        if size(D,1) == N && size(D,2) == V
            dd(:,v) = full(D(:,v));
        else
            Dv = D(:,:,v);
            if size(Dv,1) == 1 || size(Dv,2) == 1
                dd(:,v) = full(Dv(:));
            else
                dd(:,v) = full(diag(Dv));
            end
        end
    end
else
    [N,~,V] = size(L);
    Lc = cell(V,1);
    dd = zeros(N,V);
    for v = 1:V
        Lc{v} = sparse(L(:,:,v));
        if size(D,1) == N && size(D,2) == V
            dd(:,v) = full(D(:,v));
        else
            Dv = D(:,:,v);
            if size(Dv,1) == 1 || size(Dv,2) == 1
                dd(:,v) = full(Dv(:));
            else
                dd(:,v) = full(diag(Dv));
            end
        end
    end
end

% ---- view-independent normalised degree vector Dbar ----------------
dbar = sum(dd,2);
if sum(dbar) <= 0
    error('Ncut_PGD_new:degree', 'All degrees are zero.');
end
dbar = dbar / sum(dbar);

alpha = 1;
gold  = (sqrt(5)-1)/2;

for iter = 1:maxiter
    Jold = Jval(U);

    % ---- gradient of the quotient + normalised overlap ------------
    G = zeros(N,c);
    for v = 1:V
        Lu  = Lc{v} * U;
        Du  = dd(:,v) .* U;
        den = sum(U .* Du, 1);
        num = sum(U .* Lu, 1);
        invden = 1 ./ max(den, 1e-12);
        Gv = 2*(Lu .* invden) - 2*(Du .* (num .* invden.^2));
        Gv(:, den < 1e-12) = 0;
        G = G + gamma(v) * Gv;
    end

    if beta > 0
        d0 = sum(U .* (dbar .* U), 1);       % 1 x c
        O  = U' * (dbar .* U);               % c x c
        O  = O - diag(diag(O));              % j = k excluded
        d  = max(d0, 1e-12);                 % 1 x c
        den = d' * d;                        % c x c
        C  = O ./ den;
        G  = G + 4*beta * (dbar .* U) * C;
        q  = sum(O.^2 ./ den, 2) ./ d(:);    % c x 1
        G  = G - 4*beta * (dbar .* U) .* q';
        G(:, d0 < 1e-12) = 0;
    end

    % ---- backtracking line search ---------------------------------
    okstep = false;
    while alpha > 1e-5
        Unew = rntproj_rows_local(U - alpha*G, 1e-6, sigma);
        Jnew = Jval(Unew);
        if Jnew < Jold
            okstep = true;
            break;
        else
            alpha = alpha * gold;
        end
    end

    err = abs(Jnew - Jold);
    U = Unew;
    if ~okstep || err < 1e-4
        break;
    end
end

[~,idx] = max(U,[],2);

% -------------------------------------------------------------------
    function val = Jval(U)
        val = 0;
        for v = 1:V
            Lu  = Lc{v} * U;
            den = sum(U .* (dd(:,v) .* U), 1);
            num = sum(U .* Lu, 1);
            r = num ./ max(den, 1e-12);
            r(den < 1e-12) = 1e6;
            val = val + gamma(v) * sum(r);
        end
        if beta > 0
            d0 = sum(U .* (dbar .* U), 1);
            O  = U' * (dbar .* U);
            O  = O - diag(diag(O));
            d  = max(d0, 1e-12);
            den = d' * d;
            val = val + beta * sum(sum(O.^2 ./ den));
            if any(d0 < 1e-12)
                val = val + 1e6;
            end
        end
    end
end

% -------------------------------------------------------------------
function S = rntproj_rows_local(T, th, lambda)
%RNTPROJ_ROWS_LOCAL  Vectorised row-wise fuzzy simplex projection.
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

function [idx,Fm,gamma,DDS]=GCFC(data,c,M,lambda,trans,theta,beta)

if iscell(data)
    V = numel(data);
    N = size(data{1},1);
    Dv = zeros(N,V);
    L  = cell(V,1);
    Xbar = sparse(N,N);
    for v = 1:V
        A = sparse(data{v});
        Dv(:,v) = full(sum(A,2));
        L{v} = spdiags(Dv(:,v),0,N,N) - A;
        Xbar = Xbar + (1/V) * A;
    end
else
    [N,~,V] = size(data);
    Dv = zeros(N,V);
    L  = cell(V,1);
    Xbar = zeros(N,N);
    for v = 1:V
        A = sparse(data(:,:,v));
        Dv(:,v) = full(sum(A,2));
        L{v} = spdiags(Dv(:,v),0,N,N) - A;
        Xbar = Xbar + (1/V) * A;
    end
end
DDS = Dv;

len = size(M,3);

% ---- initialisation by FINCH on the equally weighted average ------
[Fm,snh] = finchpp(full(Xbar), c);
if snh == -1
    idx = -1;
    gamma = -1;
    return;
end
Fm = full(Fm);

M = full(M);
Mflat = reshape(M, V*V, len);

gamma = (1/V) * ones(V,1);

for iter = 1:1e2
    % ---- update omega (one tensor contraction) --------------------
    gg  = gamma * gamma';
    eta = Mflat' * gg(:);
    eta = max(eta, 1e-12);
    omega = 1 ./ eta;
    omega = omega / sum(omega);

    % ---- update gamma (one sparse product per view) ---------------
    H = lambda * sum(M .* reshape(omega.^2, 1, 1, len), 3);
    num = zeros(V,1);
    den = zeros(V,1);
    for v = 1:V
        LF = L{v} * Fm;
        num(v) = sum(Fm .* LF, 'all');
        den(v) = sum((Fm.^2) .* Dv(:,v), 'all');
    end
    gammanew = QPAS(H, num ./ max(den, 1e-12));

    % ---- update the fuzzy partition (accelerated PGD) -------------
    [~,Fm,alpha,errl] = Ncut_PGD_new(L, Dv, gammanew, Fm, c, 1, ...
                                     theta, beta);

    % ---- termination ---------------------------------------------
    err = sum(abs(gammanew - gamma));
    gamma = gammanew;
    if err < 1e-4 || alpha < 1e-6 || errl < 1e-6
        break;
    end
end

Fin = trans' * Fm;
[~,idx] = max(Fin,[],2);
end

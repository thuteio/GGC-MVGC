function [idx,gamma]=GCDC(data,c,M,lambda,trans)

V = numel(data);
N = size(data{1},1);
len = size(M,3);

gamma = (1/V)*ones([V 1]);

% ---- initialisation by FINCH on the weighted average view ----
Xbar = data{1} * gamma(1);
for v = 2:V
    Xbar = Xbar + gamma(v) * data{v};
end
[Fm,snh] = finchpp(Xbar, c);
if snh == -1
    idx = -1;
    gamma = -1;
    return;
end

% ---- degrees and sparse Laplacians ----
Dv = zeros(N,V);
L  = cell(V,1);
for v = 1:V
    dv = full(sum(data{v},2));
    Dv(:,v) = dv;
    L{v} = spdiags(dv, 0, N, N) - data{v};
end

% ---- precomputed stacking of the relation matrices ----
Mflat = reshape(M, V*V, len);

for iter = 1:1e3
    % ---- update omega: eta_i = gamma' M_i gamma, all i at once ----
    gg = gamma*gamma';
    eta = Mflat' * gg(:);
    eta = max(eta, 1e-12);
    omega = 1./eta;
    omega = omega/sum(omega);

    % ---- update gamma ----
    H = lambda * sum(M .* reshape(omega.^2, 1, 1, len), 3);
    num = zeros(V,1);
    den = zeros(V,1);
    for v = 1:V
        LF = L{v} * Fm;                        % sparse * dense -> dense
        num(v) = sum(sum(Fm .* LF));
        den(v) = sum(sum((Fm.^2) .* Dv(:,v)));
    end
    gammanew = QPAS(H, num ./ den);

    % ---- update the partition ----
    [~,Fm] = Ncut_CD_new(L, Dv, gammanew, Fm, c);

    % ---- termination ----
    err = sum(abs(gammanew - gamma));
    gamma = gammanew;
    if err < 1e-4
        break;
    end
end

Fin = trans' * Fm;               % map granules back to the original nodes
[~,idx] = max(Fin,[],2);
end

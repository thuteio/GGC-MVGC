function [idx,U]=Ncut_CD_new(L,D,gamma,U,c)

N = size(U,1);
V = numel(L);

% ---- one-hot partition and per-view diagonal entries ----
[~,lab] = max(U,[],2);
U = zeros(N,c);
U(sub2ind([N,c],(1:N)',lab)) = 1;
ld = zeros(N,V);
dd = zeros(N,V);
for v = 1:V
    ld(:,v) = full(diag(L{v}));
    dd(:,v) = D(:,v);
end

% ---- per-view statistics: L_v H, A, B ----
LvU = zeros(V,c,N);          % LvU(v,j,i) = i-th entry of L_v h_j
A   = zeros(V,c);
B   = zeros(V,c);
for v = 1:V
    Lu = L{v} * U;
    LvU(v,:,:) = reshape(Lu', 1, c, N);
    A(v,:) = sum(U .* Lu, 1);
    B(v,:) = dd(:,v)' * U;
end
cnt = sum(U,1);
gammaRow = gamma(:)';

for iter = 1:1e2
    change = false;
    for i = 1:N
        p = lab(i);
        if cnt(p) == 1
            continue;
        end
        ldi = ld(i,:)';
        ddi = dd(i,:)';
        % ---- removal delta: r_v(h_p - e_i) - r_v(h_p) ----
        Cp = LvU(:,p,i);
        rem = (A(:,p) - 2*Cp + ldi) ./ (B(:,p) - ddi) - A(:,p) ./ B(:,p);
        remTot = gammaRow * rem;
        % ---- addition deltas: r_v(h_j + e_i) - r_v(h_j) ----
        Cj = reshape(LvU(:,:,i), V, c);
        add = (A + 2*Cj + ldi) ./ (B + ddi) - A ./ B;
        delta = gammaRow * add + remTot;
        delta(p) = 0;
        [dr, r] = min(delta);
        if dr < 0 && r ~= p
            change = true;
            Cr = Cj(:,r);
            % partition and counts
            U(i,p) = 0;
            U(i,r) = 1;
            lab(i) = r;
            cnt(p) = cnt(p) - 1;
            cnt(r) = cnt(r) + 1;
            % incremental refresh of the quadratic forms
            A(:,p) = A(:,p) - 2*Cp + ldi;
            B(:,p) = B(:,p) - ddi;
            A(:,r) = A(:,r) + 2*Cr + ldi;
            B(:,r) = B(:,r) + ddi;
            % incremental refresh of L_v H columns p and r (row i of L_v)
            for v = 1:V
                Lr = full(L{v}(i,:));
                LvU(v,p,:) = LvU(v,p,:) - reshape(Lr, 1, 1, N);
                LvU(v,r,:) = LvU(v,r,:) + reshape(Lr, 1, 1, N);
            end
        end
    end
    if ~change
        break;
    end
end
idx = lab;
end

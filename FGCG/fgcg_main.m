function [idxset,NBG]=fgcg_main(A,c,NBG)

A = (A + A')/2;
N = size(A,1);

% ---------- per-node and per-granule quantities ----------
if issparse(A)
    Adiag = full(diag(A));
    deg   = full(sum(A,1))';
else
    Adiag = diag(A);
    deg   = sum(A,1)';
end

% ---------- neighbour lists of the graph (self-loops removed) ----------
[ii,jj,vv] = find(A);
keep = (ii ~= jj);
ii = ii(keep); jj = jj(keep); vv = vv(keep);
if isempty(ii)
    nbr = cell(N,1);
    wgt = cell(N,1);
    for i = 1:N
        nbr{i} = zeros(0,1); wgt{i} = zeros(0,1);
    end
else
    nbr = accumarray(ii, jj, [N 1], @(x){x});
    wgt = accumarray(ii, vv, [N 1], @(x){x});
end

% ---------- state variables ----------
idx   = (1:N)';
S     = Adiag;               % S_g = sum(A(sub,sub))
vol   = deg;                 % degree volume of the granule
Qst   = zeros(N,1);          % stored Q of the original Graset{}.Q
numG  = N;                   % number of non-empty granules
idxset = zeros(N, 32);
ns = 0;

while true
    change = 0;
    Nset = randperm(N);
    for t = 1:N
        i = Nset(t);
        p = idx(i);
        nb = nbr{i};
        wb = wgt{i};
        dg = numel(nb);

        if dg * 4 < N
            % ---------------- sparse adjacency: work on the neighbours ----
            g = idx(nb);
            mask = (g == p);
            hasIn = any(mask);
            if hasIn
                ownW = sum(wb(mask));
            else
                ownW = 0;
            end
            if hasIn
                volrem = vol(p) - deg(i);
                if volrem > 0
                    Qout = (S(p) - 2*ownW - Adiag(i)) / volrem - Qst(p);
                else
                    Qout = 0;
                end
            else
                Qout = 0;
            end
            sel = ~mask;
            gg  = g(sel);
            ww  = wb(sel);
            if isempty(gg)
                bestGain = -inf; bestG = 0; bestW = 0;
            else
                [ug,~,ic] = unique(gg);
                sums = accumarray(ic, ww, [numel(ug), 1]);
                voln = vol(ug) + deg(i);
                ok = voln > 0;
                gains = -inf(numel(ug),1);
                gains(ok) = Qout + (S(ug(ok)) + 2*sums(ok) + Adiag(i)) ./ voln(ok) - Qst(ug(ok));
                [bestGain, qi] = max(gains);
                if bestGain > 0
                    bestG = ug(qi);
                    bestW = sums(qi);
                else
                    bestG = 0; bestW = 0;
                end
            end
        else
            % ---------------- dense adjacency: vectorise over granules ----
            sums = accumarray(nb, wb, [N 1]);   % sums(g) = w(i,g)
            ownW = sums(p);
            hasIn = ownW > 0;
            if hasIn
                volrem = vol(p) - deg(i);
                if volrem > 0
                    Qout = (S(p) - 2*ownW - Adiag(i)) / volrem - Qst(p);
                else
                    Qout = 0;
                end
            else
                Qout = 0;
            end
            sums(p) = 0;
            voln = vol + deg(i);
            gains = -inf(N,1);
            ok = voln > 0 & sums > 0;   % only neighbouring granules are candidates
            gains(ok) = Qout + (S(ok) + 2*sums(ok) + Adiag(i)) ./ voln(ok) - Qst(ok);
            gains(p) = -inf;
            [bestGain, bestG] = max(gains);
            if bestGain > 0
                bestW = sums(bestG);
            else
                bestG = 0; bestW = 0;
            end
        end

        if bestGain > 0 && bestG > 0
            % ---- remove i from p ----
            S(p)   = S(p) - 2*ownW - Adiag(i);
            vol(p) = vol(p) - deg(i);
            change = 1;
            if hasIn
                if vol(p) > 0
                    Qst(p) = S(p) / vol(p);
                else
                    S(p) = 0; vol(p) = 0; Qst(p) = 0;
                end
            elseif vol(p) <= 0
                S(p) = 0; vol(p) = 0;      % original leaves Qst untouched
            end
            if vol(p) <= 0
                numG = numG - 1;
            end
            % ---- add i to bestG ----
            S(bestG)   = S(bestG) + 2*bestW + Adiag(i);
            vol(bestG) = vol(bestG) + deg(i);
            Qst(bestG) = S(bestG) / vol(bestG);
            idx(i) = bestG;
        end
    end

    if change == 0 || numG < c
        break;
    end

    % ---- record the state ----
    ns = ns + 1;
    if ns > size(idxset,2)
        idxset = [idxset, zeros(N, size(idxset,2))]; %#ok<AGROW>
    end
    idxset(:,ns) = idx;

    % ---- block co-occurrence accounting (fused in the sweep) ----
    [si, order] = sort(idx);
    bnd = [true; diff(si) ~= 0; true];
    bnd = find(bnd);
    for q = 1:numel(bnd)-1
        s = bnd(q); e = bnd(q+1) - 1;
        if e > s                        % skip singletons (diagonal only)
            mem = order(s:e);
            NBG(mem,mem) = NBG(mem,mem) + 1;
        end
    end
end

idxset = idxset(:,1:ns);
if ns == 0
    idxset = idx;
    [si, order] = sort(idx);
    bnd = find([true; diff(si) ~= 0; true]);
    for q = 1:numel(bnd)-1
        s = bnd(q); e = bnd(q+1) - 1;
        if e > s
            mem = order(s:e);
            NBG(mem,mem) = NBG(mem,mem) + 1;
        end
    end
end
end

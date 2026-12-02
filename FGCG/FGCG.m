function [data,trans,GGC] = FGCG(data,c,p)


N = size(data{1},1);
V = numel(data);
GGC = cell(V,1);
NBG = zeros(N,N,'int8');
totp = 0;
for v = 1:V
    [GGC{v},NBG] = fgcg_main(data{v},c,NBG);
    totp = totp + size(GGC{v},2);
end

% ---- thresholded co-occurrence relation and its connected components ----
NBG(1:N+1:end) = 0;
trun = round(totp*p);
[ri, ci] = find(NBG > trun);
if isempty(ri)
    lab = (1:N)';
else
    g = graph(ri, ci, [], N);
    lab = conncomp(g)';
end
[~,~,lab] = unique(lab);
gnum = max(lab);

% ---- sparse indicator matrix (gnum-by-N rows are the granules) ----
trans  = sparse(lab, 1:N, 1, gnum, N);
d      = sum(trans,2);
transD = spdiags(d.^(-1/2), 0, gnum, gnum) * trans;   % sparse row scaling
dataOut = cell(V,1);
for v = 1:V
    H = transD * data{v} * transD';
    H(1:gnum+1:end) = 0;
    dataOut{v} = H;
end
data = dataOut;
end

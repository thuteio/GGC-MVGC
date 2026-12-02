function M = MSA(GGC)
V = length(GGC);
M = zeros([V V 3]);
[M(:,:,1), M(:,:,2), M(:,:,3)] = msa_all(GGC);
end

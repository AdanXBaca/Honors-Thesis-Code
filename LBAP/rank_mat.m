function C = rank_mat(M)
% Replaces each entry of M with its rank (1 = smallest) among all entries.
% Ties are broken arbitrarily by MATLAB's sort. Used to convert a distance
% cost matrix into an ordinal rank matrix for the threshold algorithm.
[r,c] = size(M);
[~,indices] = sort(M(:));
C = zeros(size(M(:)));
C(indices) = 1:length(M(:));
C = reshape(C, r, c);
end


function assignment = find_matching(C, c_star)
% finds a perfect matching in the bipartite graph G[c_star]
% Args:
%   C - cost matrix
%   c_star - current threshold
% Returns:
%   assignment - assignment vector

n = size(C, 1);
adj = C <= c_star;
[assignment, has_matching] = max_matching(adj);
if ~has_matching
    disp(C);
    disp(c_star);
    error('No perfect matching found in G[c_star]');
end
end

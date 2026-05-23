function [matching, has_matching] = feasibility_check(C, c_star)
% checks if there is a perfect matching in the bipartite graph G[c_star]
% Args:
%   C - cost matrix
%   c_star - current threshold
% Returns:
%   has_matching - True if a perfect matching exists
n = size(C, 1);
adj = C <= c_star;
[matching, has_matching] = max_matching(adj);
end
function [assignment, has_matching] = max_matching(adj)
% finds maximum matching in a bipartite graph using DFS
% Args:
%   adj - adjacency matrix (n x n)
% Returns:
%   assignment - assignment vector
%   has_matching - True if perfect matching exists
n = size(adj, 1);
match_to = zeros(n, 1);
result = 0;

for u = 1:n
    visited = false(n, 1);
    if bpm(u, visited)
        result = result + 1;
    end
end

if result == n
    has_matching = true;
    assignment = zeros(n, 1);
    for u = 1:n
        if sum(match_to == u)
            assignment(u) = find(match_to == u);
        end
    end
else
    has_matching = false;
    assignment = zeros(n, 1);
    for u = 1:n
        if sum(match_to == u)
            assignment(u) = find(match_to == u);
        end
    end
end

    function res = bpm(u, visited)
        for v = 1:n
            if adj(u, v) && ~visited(v)
                visited(v) = true;
                if match_to(v) == 0 || bpm(match_to(v), visited)
                    match_to(v) = u;
                    res = true;
                    return;
                end
            end
        end
        res = false;
    end
end




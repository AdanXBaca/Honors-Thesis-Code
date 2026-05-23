function [z, assignment] = threshold_algorithm(C)
% Solves the Linear Bottleneck Assignment Problem (LBAP) via binary search.
%
% Finds the permutation sigma minimising max_i C(i, sigma(i)) by binary-
% searching over candidate threshold values and checking perfect-matching
% feasibility via feasibility_check / find_matching.
%
% Input:
%   C          - (n x n) cost matrix (use rank_mat output for scale invariance)
%
% Outputs:
%   z          - optimal bottleneck cost
%   assignment - (1 x n) assignment vector: car i goes to goal assignment(i)
n = size(C, 1);
c0 = min(C(:));
c1 = max(C(:));

if c0 == c1
    z = c0;
    assignment = 1:n; 
else
    executed_c0 = false;
    while true
        C_star = C(C > c0 & C < c1);
        if isempty(C_star)
            break;
        end

        sorted_C_star = sort(C_star);
        n_elements = numel(C_star);
        half_n = n_elements / 2;
        idx = ceil(half_n);
        c_star = sorted_C_star(idx);


        [p, has_matching] = feasibility_check(C, c_star);
        if has_matching
            c1 = c_star;
        else
            c0 = c_star;
        end
        if c1 - c0 <= 1
            break;
        end
    end

    if ~executed_c0
        [p, has_matching_c0] = feasibility_check(C, c0);
        executed_c0 = true;
        if has_matching_c0
            c1 = c0;
        end
    end

    assignment = find_matching(C, c1);
    z = c1;

end
end






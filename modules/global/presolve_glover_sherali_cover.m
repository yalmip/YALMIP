function [L,U] = presolve_glover_sherali_cover(row,p)
% Second-order cover inequalities
% Fred Glover · Hanif D. Sherali
% Assumed input format row*[1;x] >=0

% Use the same column order for projection and recovery, including
% models in which the binary list is a permutation of all variables.
binary = reshape(p.binary_variables,1,[]);
fixed = binary(p.lb(binary)==1);
binary = binary(p.lb(binary)~=1 & p.ub(binary)~=0);
if isempty(binary) || ~isfinite(row(1))
    L = [];
    U = [];
    return
end

u = p.binarycardinality.up - numel(fixed);
d = p.binarycardinality.down - numel(fixed);
if ~isempty(fixed)
    % Fixed terms can nearly cancel the constant. Relax the row in
    % the original scale before the free variables are examined.
    terms = row([1 1+fixed]);
    scale = full(sum(abs(terms)));
    if ~isfinite(scale)
        L = [];
        U = [];
        return
    end
    row(1) = sum(terms) + (numel(terms)+1)*eps(scale);
end

% Extract knapsack ax>=a0
a = row(1+binary);
a0 = -row(1);

% Core method
[L_,U_] = glover_sherali_raw(a,a0,u,d);
    
% Map back to binary positions
L = -inf(length(p.c),1);
U = inf(length(p.c),1);
L(binary) = L_;
U(binary) = U_;


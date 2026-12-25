function B = transposeSparseBasis(B,n,m)
% Map stored coefficients directly from an n-by-m matrix to its transpose.
[i,j,v] = find(B);
i = mod(i-1,n)*m + floor((i-1)/n) + 1;
B = sparse(i,j,v,n*m,size(B,2));

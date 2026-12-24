function X = transformFourierBasis(X,N,transform)
% Truncate the sparse input before allocating any dense FFT workspace.
validateattributes(N,{'numeric'},{'scalar','real','finite','integer','nonnegative'});
N = double(N);
if N < length(X)
    X.basis = X.basis(1:N,:);
    used = find(any(X.basis(:,2:end),1));
    X.lmi_variables = X.lmi_variables(used);
    X.basis = X.basis(:,[1 1+used]);
end
if size(X,1)==1
    X.dim = [1 N];
else
    X.dim = [N 1];
end
if N==0
    X = zeros(X.dim);
    return
end
% Transform each coefficient column in blocks, including the constant.
width = max(1,floor(2^20/N));
blocks = cell(1,ceil(size(X.basis,2)/width));
for i = 1:numel(blocks)
    cols = (i-1)*width+1:min(i*width,size(X.basis,2));
    blocks{i} = sparse(transform(full(X.basis(:,cols)),N,1));
end
X.basis = [blocks{:}];
X.conicinfo = [0 0];
X = clean(X);

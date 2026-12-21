function X = ifft(x,N)
%IFFT (overloaded)
if min(size(x))>1
    error('IFFT currently only supported for vectors');
end
if nargin<2 || isempty(N)
    N = length(x);
end
validateattributes(N,{'numeric'},{'scalar','integer','nonnegative'});

% Transform the coefficient columns in blocks to bound dense temporaries.
X = x;
width = max(1,floor(2^20/max(N,length(x))));
blocks = cell(1,ceil(size(x.basis,2)/width));
for i = 1:numel(blocks)
    cols = (i-1)*width+1:min(i*width,size(x.basis,2));
    blocks{i} = sparse(ifft(full(x.basis(:,cols)),N,1));
end
X.basis = [blocks{:}];
if size(x,1)==1
    X.dim = [1 N];
else
    X.dim = [N 1];
end
X.conicinfo = [0 0];
X = clean(X);

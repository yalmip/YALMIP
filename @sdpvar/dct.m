function X = dct(x,N)
%DCT (overloaded)
if min(size(x))>1
    error('DCT currently only supported for vectors');
end
if nargin<2 || isempty(N)
    N = length(x);
end
validateattributes(N,{'numeric'},{'scalar','integer','nonnegative'});

% Orthonormal DCT-II of each coefficient column. The even extension
% avoids a dense cosine matrix and requires no signal processing toolbox.
X = x;
if N==0
    X.basis = sparse(0,size(x.basis,2));
else
    w = exp((-1i*pi/(2*N))*(0:N-1)')/sqrt(2*N);
    w(1) = w(1)/sqrt(2);
    width = max(1,floor(2^19/N));
    blocks = cell(1,ceil(size(x.basis,2)/width));
    for i = 1:numel(blocks)
        cols = (i-1)*width+1:min(i*width,size(x.basis,2));
        count = min(N,length(x));
        B = full(x.basis(1:count,cols));
        B = [B;zeros(N-count,numel(cols))];
        F = fft([B;flipud(B)],[],1);
        C = bsxfun(@times,w,F(1:N,:));
        if isreal(B)
            C = real(C);
        end
        blocks{i} = sparse(C);
    end
    X.basis = [blocks{:}];
end
if size(x,1)==1
    X.dim = [1 N];
else
    X.dim = [N 1];
end
X.conicinfo = [0 0];
X = clean(X);

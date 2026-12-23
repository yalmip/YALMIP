function Y = max(X,aux,workdim)
%MAX (overloaded)

xdim = size(X);
if nargin==2
    [X,aux,dim] = expandNDElements(X,aux);
    Y = reshape(max(X,aux),dim);
    return
elseif nargin==1
    workdim = find(xdim~=1,1);
elseif ~isempty(aux)
    error('MAX with two matrices to compare and a working dimension is not supported in MATLAB.');
else
    validateattributes(workdim,{'numeric'},{'real','scalar','positive','integer'});
end

if isempty(workdim) || workdim>length(xdim) || xdim(workdim)==1
    Y = X;
    return
end
% Move the reduction dimension first, preserving the order of all other axes.
if workdim~=1
    X = permute(X,[workdim 1:workdim-1 workdim+1:length(xdim)]);
end
Y = max(reshape(X,xdim(workdim),[]),[],1);
xdim(workdim) = 1;
Y = reshape(Y,xdim);

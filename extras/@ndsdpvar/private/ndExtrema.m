function Y = ndExtrema(op,X,aux,workdim)
% Apply the matrix MIN or MAX to matching elements or along one axis.

xdim = size(X);
if nargin==3
    [X,aux,dim] = expandNDElements(X,aux);
    Y = reshape(feval(op,X,aux),dim);
    return
elseif nargin==2
    workdim = find(xdim~=1,1);
elseif ~isempty(aux)
    error('%s with two matrices to compare and a working dimension is not supported in MATLAB.',upper(op));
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
Y = feval(op,reshape(X,xdim(workdim),[]),[],1);
xdim(workdim) = 1;
Y = reshape(Y,xdim);

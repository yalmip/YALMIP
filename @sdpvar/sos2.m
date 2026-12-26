function X=sos2(X,weights,dim)
%SOS2 Declare special ordered set of type 2
%
% F = sos2(p,w,dim)
%
% Input
%  p   : SDPVAR object
%  w   : Adjacency weights (optional)
%  dim : Operate down each column (1, default) or across each row (2)
%
% Output
%  F : CONSTRAINT object
%
% See also sos1

% Normalize arguments
if nargin < 3
    dim = 1;
end
if nargin < 2
    weights = [];
end

if ~isscalar(dim) || ~(dim==1 || dim==2)
    error('DIM should be 1 or 2');
end
if dim == 2
    X = sos2(X',weights);
    return
end

if length(size(X))>2
    error('SOS2 not support for nD arrays');
end

% Matrix case by recursive calls
if min(size(X))>1
    Y = [];
    for i = 1:size(X,2)
        T.type = '()';
        T.subs{1} = ':';
        T.subs{2} = i;
        Y = [Y;sos2(subsref(X,T),weights)];
    end
    X = Y;
    return
end

if isempty(weights)
    weights = 1:length(X);
else
    weights = findOutWeights(X,weights);
end
if numel(weights)~=numel(X) || ~isreal(weights) || any(~isfinite(weights)) || numel(unique(weights))~=numel(X)
    error('YALMIP:InvalidSOS2Weights','SOS2 requires one distinct finite real weight per member.');
end
% Both the native export and the binary reformulation use variable ID
% order. Each basis column identifies the corresponding input position.
B = X.basis(:,2:end);
if nnz(X.basis(:,1)) || any(sum(spones(B),1)~=1) || any(sum(spones(B),2)~=1)
    error('YALMIP:InvalidSOS2Members','SOS2 members must be distinct individual variables.');
end
[position,~] = find(B);
X.typeflag = 50;
X.extra.sosweights = weights(position);
X = lmi(X);

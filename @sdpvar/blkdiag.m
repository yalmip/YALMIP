function y = blkdiag(varargin)
%BLKDIAG (overloaded)

if nargin<2
    y=varargin{1};
    return
end

% Collect block offsets and the global order of coefficient columns.
n = zeros(1,nargin);
m = zeros(1,nargin);
vars = cell(1,nargin);
for k = 1:nargin
    block = varargin{k};
    [n(k),m(k)] = size(block);
    if isa(block,'sdpvar')
        vars{k} = block.lmi_variables;
    end
end
rowOffset = cumsum([0 n]);
colOffset = cumsum([0 m]);
nr = rowOffset(end);
nc = colOffset(end);
allvars = unique([vars{:}]);

% Map only the nonzeros. A dense table of linear indices for all blocks
% would also allocate space for every off-diagonal zero.
rows = cell(1,nargin);
cols = cell(1,nargin);
coeffs = cell(1,nargin);
for k = 1:nargin
    block = varargin{k};
    if isa(block,'sdpvar')
        [i,j,v] = find(block.basis);
        [~,where] = ismember(vars{k},allvars);
        map = [1 1+where];
        cols{k} = reshape(map(j),[],1);
    else
        [i,~,v] = find(block(:));
        cols{k} = ones(numel(i),1);
    end
    i = i(:)-1;
    rows{k} = 1+rowOffset(k)+mod(i,n(k))+nr*(colOffset(k)+floor(i/n(k)));
    % Integer blocks must not cast the entire coefficient list to integers.
    coeffs{k} = double(v(:));
end
B = sparse(vertcat(rows{:}),vertcat(cols{:}),vertcat(coeffs{:}),nr*nc,1+numel(allvars));
y = sdpvar(nr,nc,[],allvars,B);
y.conicinfo = [0 0];

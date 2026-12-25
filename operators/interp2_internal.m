function varargout = interp2_internal(varargin)
%INTERP2_INTERNAL (overloaded)

switch class(varargin{1})
    
    case 'double'
        if any(strcmpi(varargin{5},{'graph','lp','milp','sos2'}))
            varargout{1} = triangleValue(varargin{1:4});
            return
        end
        varargout{1} = interp2(varargin{2},varargin{3},varargin{4},varargin{1}(1),varargin{1}(2),varargin{5});
        
    case 'char'
        
        t = varargin{2};
        x = varargin{3}(1);
        y = varargin{3}(2);
        xi = varargin{4};
        yi = varargin{5};
        zi = varargin{6};
        method = varargin{7};
        
        % YALMIP requests a graph model
        if isequal(varargin{1},'graph')
            
            % Are we actually asking for a graph model?
            if strcmpi(method,'graph') || strcmpi(method,'lp')
                % Compute hyperplanes if possible
                [convexconcave,A,B] = isconvexmeshdata(xi,yi,zi);                
                if convexconcave == 1                
                    % Data convex, create epi-graph
                    F = [[x y t]*A + B >= 0, min(min(xi)) <= x <= max(max(xi)),min(min(yi)) <= y <= max(max(yi))];
                    mono = 'none';
                    def = 'none';
                    operator = struct('convexity','convex','monotonicity',mono,'definiteness',def,'model','graph');
                elseif convexconcave == -1       
                     % Data concave, create hypograph
                    F = [[x y t]*A + B <= 0, min(min(xi)) <= x <= max(max(xi)),min(min(yi)) <= y <= max(max(yi))];
                    mono = 'none';
                    def = 'none';                    
                    operator = struct('convexity','concave','monotonicity',mono,'definiteness',def,'model','graph');
                else
                    % Data is indefinite
                    F = [];
                    operator = [];
                end
            else
                F = [];
                operator = [];
            end
            varargout{1} = F;
            varargout{2} = operator;
            varargout{3} = varargin{3};
            
        else
            if strcmpi(method,'graph')
                % We want graph, YALMIP asks for exact representation
                varargout{1} = [];
                varargout{2} = [];
                varargout{3} = varargin{3};
            
            elseif strcmpi(method,'sos2') || strcmpi(method,'milp') || strcmpi(method,'lp')
                
                [N,M] = size(xi);
                Lambda = sdpvar(N,M,'full');
                colsos = sdpvar(M,1,'full');
                rowsos = sdpvar(N,1,'full');
                F = [sum(Lambda(:))==1, Lambda(:) >= 0];
                F = [F, colsos == sum(Lambda,1)'];
                F = [F, rowsos == sum(Lambda,2)];
                F = [F, 0 <= colsos <= 1, 0 <= rowsos <= 1];
                F = [F, sos2(colsos), sos2(rowsos)];
                F = [F, t == zi(:)'*Lambda(:), x == xi(:)'*Lambda(:), y == yi(:)'*Lambda(:)];

                % Row and column adjacency select a cell. Its opposite
                % corners (i,j) and (i+1,j+1) must not both carry mass.
                % Adjacent anti-diagonal sums select one of the two
                % triangles used by isconvexmeshdata and triangleValue.
                index = bsxfun(@plus,(1:N)',0:M-1);
                S = sparse(index(:),1:N*M,1,N+M-1,N*M);
                diagonal = sdpvar(N+M-1,1);
                F = [F, diagonal == S*Lambda(:), 0 <= diagonal <= 1, sos2(diagonal)];
                operator = struct('convexity','none','monotonicity','none','definiteness','none','model','integer');
                varargout{1} = F;
                varargout{2} = operator;
                varargout{3} = varargin{3};
                
            else
                L = [min(varargin{4}(:));min(varargin{5}(:))];
                U = [max(varargin{4}(:));max(varargin{5}(:))];
                operator = struct('convexity','none','monotonicity','none','definiteness','none','model','callback');
                operator.bounds = @bounds;
                varargout{1} = [L <= varargin{3} <= U];
                varargout{2} = operator;
                varargout{3} = varargin{3};
            end
        end
    otherwise
        error('SDPVAR/INTERP2_INTERNAL called with strange argument');
end

function v = triangleValue(q,x,y,z)
% For a skewed mesh, locate the point in the explicit grid triangles.
if ~isvector(x) && (any(any(bsxfun(@ne,x,x(1,:)))) || any(any(bsxfun(@ne,y,y(:,1)))))
    n = size(x,1);
    k = reshape(1:numel(x),size(x));
    k = k(1:end-1,1:end-1);
    k = k(:);
    cells = [k k+n k+1; k+n+1 k+1 k+n];
    mesh = triangulation(cells,x(:),y(:));
    [i,weights] = pointLocation(mesh,q(:)');
    if isnan(i)
        v = NaN;
    else
        v = weights*reshape(z(cells(i,:)),3,1);
    end
    return
end
% Use the grid's own ordering so descending axes keep the same diagonal.
if ~isvector(x), x = x(1,:); end
if ~isvector(y), y = y(:,1); end
[j,u] = cellCoordinate(x,q(1));
[i,w] = cellCoordinate(y,q(2));
if isempty(i) || isempty(j)
    v = NaN;
elseif u+w <= 1
    v = (1-u-w)*z(i,j) + u*z(i,j+1) + w*z(i+1,j);
else
    v = (u+w-1)*z(i+1,j+1) + (1-u)*z(i+1,j) + (1-w)*z(i,j+1);
end

function [k,t] = cellCoordinate(knots,q)
if knots(1) > knots(end)
    knots = -knots;
    q = -q;
end
k = [];
t = [];
if q >= knots(1) && q <= knots(end)
    k = min(find(knots <= q,1,'last'),numel(knots)-1);
    t = (q-knots(k))/(knots(k+1)-knots(k));
end

function [L,U] = bounds(xL,xU,x,y,z,method)
if ~isvector(x), x = x(1,:); end
if ~isvector(y), y = y(:,1); end
xL = max(xL(:),[min(x);min(y)]);
xU = min(xU(:),[max(x);max(y)]);
if any(xL > xU)
    L = inf;
    U = -inf;
elseif all(xL == xU)
    L = interp2(x,y,z,xL(1),xL(2),method);
    U = L;
elseif strcmpi(method,'linear') || strcmpi(method,'nearest')
    % A bilinear patch attains its extrema at the corners of the
    % clipped cell. The same points cover all nearest-neighbor values.
    tx = [xL(1);reshape(x(x>xL(1) & x<xU(1)),[],1);xU(1)];
    ty = [xL(2);reshape(y(y>xL(2) & y<xU(2)),[],1);xU(2)];
    [X,Y] = meshgrid(tx,ty);
    Z = interp2(x,y,z,X,Y,method);
    L = min(Z(:));
    U = max(Z(:));
else
    % Splines can overshoot between samples by an arbitrary amount.
    % Preserve the caller's bounds until a certified enclosure is available.
    L = -inf;
    U = inf;
end

function [y,loc]=min(varargin)
%MIN (overloaded)
%
% t = MIN(X)
% t = MIN(X,Y)
% t = MIN(X,[],DIM)
%
% Creates an internal structure relating the variable t with concave
% operator MIN(X).
%
% The variable t is primarily meant to be used in convexity preserving
% operations such as t>=0, maximize t etc.
%
% If the variable is used in a non-convexity preserving operation, such as
% t<=0, a mixed integer model will be derived.
%
% See built-in MIN for syntax.

% MIN is implemented as a nonlinear operator.
% However, for performance issues, it is not
% implemented in the default high-level way.
%
% The return of the double value and the
% construction of the epigraph/milp is done
% in the file model.m
%
% To study a better example of how to create
% your own nonlinear operator, check the
% function sdpvar/norm instead

% To simplify code flow, code for different #output/inputs
if nargout == 2 || (nargin~=2 && ~isreal(varargin{1}))
    [y,loc] = max_with_loc('ascend',varargin{:});
    return
end

switch nargin
    case 1
        % Three cases:
        % 1. One scalar input, return same as output
        % 2. A vector input should give scalar output
        % 3. Matrix input returns vector output
        X = varargin{1};
        
        if max(size(X))==1
            y = X;
            return
        elseif min(size(X))==1
            
            
            X = removeInf(X);
            if isnumeric(X)
                y = min(X);
            elseif length(X) == 1
                y = X;
            else
                y = yalmip('define','min_internal',X);
                reDeclareForBinaryMax(y,X);
            end
            return
        else
            % This is just short hand for general command
            y = min(X,[],1);
        end
        
    case 2
        
        X = varargin{1};
        Y = varargin{2};
        if (~isa(X,'sdpvar') && ndims(X)>2) || (~isa(Y,'sdpvar') && ndims(Y)>2)
            [X,Y,dim] = expandNDElements(X,Y);
            y = reshape(min(X,Y),dim);
            return
        end
        [nx,mx] = size(X);
        [ny,my] = size(Y);
        if ~((nx*mx==1) | (ny*my==1))
            % No scalar, so they have to match
            if ~((nx==ny) & (mx==my))
                error('Array dimensions must match.');
            end
        end
        
        % Convert to compatible matrices
        if nx*mx==0 || ny*my==0
            y = [];
            return
        elseif nx*mx==1
            X = X*ones(ny,my);
            nx = ny;
            mx = my;
        elseif ny*my==1
            Y = Y*ones(nx,mx);
            ny = nx;
            my = mx;
        end
        
        if nx*mx==1
            y = min([X Y]);
            return
        end
        % Each row is an independent minimum. Keep numeric pairs and
        % infinities out of the operator map, as for a scalar reduction.
        pairs = [reshape(X,[],1) reshape(Y,[],1)];
        if ~isreal(pairs)
            % Complex reductions keep both components of the selected value.
            y = reshape(min(pairs,[],2),nx,mx);
            return
        end
        B = getbase(pairs);
        if any(~isfinite(B(:,1)))
            elements = cell(nx*mx,1);
            for i = 1:numel(elements)
                elements{i} = min(extsubsref(pairs,i,1:2));
            end
            y = reshape(vertcat(elements{:}),nx,mx);
            return
        end
        active = any(reshape(any(B(:,2:end),2),[],2),2);
        if all(active)
            y = yalmip('defineMinPairs',pairs);
        else
            values = reshape(B(:,1),[],2);
            y = min(values,[],2);
            if any(active)
                k = find(active);
                y(k) = 0;
                y = y + sparse(k,1:numel(k),1,numel(y),numel(k))* ...
                    yalmip('defineMinPairs',extsubsref(pairs,k,1:2));
            end
        end
        y = reshape(y,nx,mx);
        
    case 3
        
        X = varargin{1};
        Y = varargin{2};
        DIM = varargin{3};
        
        if ~(isa(X,'sdpvar') & isempty(Y))
            error('MIN with two matrices to compare and a working dimension is not supported.');
        end
        
        if ~isa(DIM,'double')
            error('Dimension argument must be 1 or 2.');
        end
        
        if ~(length(DIM)==1)
            error('Dimension argument must be 1 or 2.');
        end
        
        if ~(DIM==1 | DIM==2)
            error('Dimension argument must be 1 or 2.');
        end
        
        if DIM==1
            % Create one extended variable per column
            y = [];
            for i = 1:size(X,2)
                inparg = extsubsref(X,1:size(X,1),i);
                if isnumeric(inparg)
                    y = [y min(inparg)];
                    continue
                end
                inparg = removeInf(inparg);
                if  isnumeric(inparg)
                    y = [y min(inparg)];
                elseif isa(inparg,'sdpvar')
                    z = yalmip('define','min_internal',inparg);
                    y = [y z];
                    reDeclareForBinaryMax(z,inparg);
                else
                    y = [y min(inparg)];
                end
            end
        else
            % Re-use code recursively
            y = min(X',[],1)';
        end
        
    otherwise
        error('Too many input arguments.')
end


function X = removeInf(X)
Xbase = getbase(X);
infs = find( isinf(Xbase(:,1)) & (Xbase(:,1)>0));
if ~isempty(infs)
    X.basis(infs,:) = [];
    if X.dim(1)>X.dim(2)
        X.dim(1) = X.dim(1) - length(infs);
    else
        X.dim(2) = X.dim(2) - length(infs);
    end
end
infs = find(isinf(Xbase(:,1)) & (Xbase(:,1)<0));
if ~isempty(infs)
    X = -inf;
end

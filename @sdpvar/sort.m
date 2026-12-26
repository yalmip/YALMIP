function varargout=sort(varargin)
%SORT (overloaded)
%
% [t,loc] = sort(x)
%
% The variable t will be the sorted version of x.
%
% SORT is implemented in the nonlinear operator framework using a big-M
% model for real inputs. Complex sorting supports value evaluation only.

switch class(varargin{1})

    case 'sdpvar' % Overloaded operator for SDPVAR objects. Pass on args and save them.
        
        x = varargin{1};
        dim = 1 + (size(x,1)==1);
        direction = 'ascend';
        if nargin>=2 && isnumeric(varargin{2})
            dim = varargin{2};
            validateattributes(dim,{'numeric'},{'scalar','integer','positive'});
            if nargin==3
                direction = varargin{3};
            end
        elseif nargin==2
            direction = varargin{2};
        elseif nargin>2
            error('Expected sort(X,dim,direction).');
        end
        if nargin>3 || ~any(strcmpi(direction,{'ascend','descend'}))
            error('Sort direction should be ''ascend'' or ''descend''');
        end
        if dim>2 || size(x,dim)==1
            varargout{1} = x;
            varargout{2} = ones(size(x));
            return
        elseif ~isreal(x)
            % Negating a complex number preserves its magnitude. Keep
            % the requested order, including MATLAB's phase tie break.
            n = numel(x);
            v = yalmip('definemulti','complex_sort_internal',x,dim,direction,[3*n 1]);
            y = extsubsref(v,1:n)+1i*extsubsref(v,n+(1:n));
            varargout{1} = reshape(y,size(x));
            varargout{2} = reshape(extsubsref(v,2*n+(1:n)),size(x));
            return
        elseif strcmpi(direction,'descend')
            % Ascending order of -x preserves the input order of ties.
            [y,loc] = sort(-x,dim);
            varargout{1} = -y;
            varargout{2} = loc;
            return
        elseif min(size(x)) > 1
            [varargout{1},varargout{2}] = matrix_sdpvar_sort(x,dim);
            return
        end
      
        data.D = binvar(length(x),length(x),'full');
        data.V = sdpvar(length(x),length(x),'full');
        y = [];

        for i = 1:length(x)
            data.i = i;
            data.isthisloc = 0;
            y = [y;yalmip('define',mfilename,x,data)];%i,P,V)];
        end
        loc = [];
        for i = 1:length(x)
            data.i = i;
            data.isthisloc = 1;
            loc = [loc;yalmip('define',mfilename,x,data)];
        end
        [n,m] = size(x);
        varargout{1} = reshape(y,n,m);
        varargout{2} = reshape(loc,n,m);

    case 'char' % YALMIP send 'graph' when it wants the epigraph or hypograph

        t = varargin{2};
        X = varargin{3};
        data = varargin{4};

        % Call external to allow subsrefs in classs        
        [F,vars] = sort_internal(t,X,data);

        varargout{1} = F;
        varargout{2} = struct('convexity','none','monotonicity','none','definiteness','none','model','integer');
        varargout{3} = X;

        % Inofficial way to model several nonlinear variables in
        % one call
        varargout{2}.models = vars;
    otherwise
        error(['SDPVAR/' upper(mfilename) ' called with weird argument']);
end

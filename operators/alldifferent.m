function varargout=alldifferent(varargin)

switch class(varargin{1})

    case 'double'
        x = varargin{1};
        x = sort(x(:));
        varargout{1} = all(diff(x) > 0);

    case 'sdpvar'
        if numel(varargin{1})<2
            varargout{1} = lmi([]);
        else
            varargout{1} = setupMeta(lmi([]), mfilename,varargin{:});
        end

    case 'char'
        x = varargin{3};
        [nx,mx] = size(x);
        x = reshape(x,nx*mx,1);

        [M,m] = derivebounds(x);
        if is(x,'lpcone') && isIntegerAffineArgument(x,true) && ...
                1+floor(max(M))-ceil(min(m)) == length(x)
            % Simple permutation of x from given numbers
            n = nx*mx;
            B = binvar(n,n,'full');
            F = [x == B*(ceil(min(m)):floor(max(M)))', sum(B,1)==1,sum(B,2)==1];
        else
            % Scale each discrete difference to an integer row before
            % enforcing a unit separation. Continuous rows retain the
            % original one-unit minimum distance.
            pairs = nchoosek(1:nx*mx,2);
            delta = x(pairs(:,1))-x(pairs(:,2));
            if isnumeric(delta)
                % All variables cancelled. A zero difference must still
                % make the model infeasible.
                delta = sign(delta);
                M = ones(size(delta));
                m = -M;
            else
                [delta,~,failed] = normalizeDiscreteRows(delta);
                if failed
                    error('YALMIP:alldifferent:UnknownSeparation', ...
                        'Cannot establish a discrete separation for ALLDIFFERENT.')
                end
                [M,m] = derivebounds(delta);
            end
            d = binvar(size(pairs,1),1);
            F = [delta >= 1+(m-1).*d, delta <= -1+(M+1).*(1-d)];
        end
        
        varargout{1} = F;
        varargout{2} = struct('convexity','none','monotonicity','none','definiteness','none','extra','marker','model','integer');
        varargout{3} = varargin{3};
end

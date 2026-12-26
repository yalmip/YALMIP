function varargout = milpsubsref(varargin)
%MILPSUBSREF Index an array using decision variables.

switch class(varargin{1})
    case 'double'
        dims = indexDimensions(varargin{1},numel(varargin{2}.subs));
        for i = 1:numel(varargin{2}.subs)
            if ~ischar(varargin{2}.subs{i})
                % Solvers enforce the index equality to a tolerance. Only
                % snap small residuals, not arbitrary fractional indices.
                idx = double(varargin{2}.subs{i});
                nearest = round(idx);
                if any(~isfinite(idx(:)) | abs(nearest(:)-idx(:))>1e-6 | ...
                        nearest(:)<1 | nearest(:)>dims(i))
                    varargout{1} = nan;
                    return
                end
                varargin{2}.subs{i} = nearest;
            end
        end
        varargout{1} = subsref(varargin{:});

    case {'sdpvar','ndsdpvar'}
        X = varargin{1};
        ref = varargin{2};
        subs = ref.subs;
        dims = indexDimensions(X,numel(subs));
        for k = 1:numel(subs)
            if isequal(subs{k},':')
                subs{k} = 1:dims(k);
            elseif islogical(subs{k})
                subs{k} = find(subs{k});
            end
        end
        counts = cellfun(@numel,subs);
        shape = counts;
        if numel(subs)==1
            shape = size(subs{1});
            % Linear indexing of a vector by a vector keeps the source's
            % orientation. Otherwise the index array determines the shape.
            if numel(size(X))==2 && min(size(X))==1 && numel(X)>1 && ...
                    numel(shape)==2 && min(shape)==1
                if size(X,1)==1
                    shape = [1 counts];
                else
                    shape = [counts 1];
                end
            end
        end
        if any(counts==0)
            varargout{1} = zeros(shape);
            return
        end
        % Enumerate the requested entries in MATLAB column-major order.
        entries = cell(prod(counts),1);
        for j = 1:numel(entries)
            pos = j-1;
            for k = 1:numel(subs)
                if counts(k)==1
                    ref.subs{k} = subs{k};
                else
                    ref.subs{k} = subs{k}(1+mod(pos,counts(k)));
                    pos = floor(pos/counts(k));
                end
            end
            if all(cellfun(@isnumeric,ref.subs))
                entries{j} = subsref(X,ref);
            else
                entries{j} = yalmip('define',mfilename,X,ref);
            end
        end
        varargout{1} = reshape(vertcat(entries{:}),shape);

    case 'char'
        X = varargin{3};
        Y = varargin{2};
        subs = varargin{4}.subs;
        dims = indexDimensions(X,numel(subs));
        strides = cumprod([1 dims(1:end-1)]);
        % Keep only the entries matching the fixed coordinates.
        positions = 1;
        active = false(size(subs));
        for k = 1:numel(subs)
            if isa(subs{k},'sdpvar')
                active(k) = true;
                offset = 0:dims(k)-1;
            else
                idx = subs{k};
                if ~isscalar(idx) || ~isreal(idx) || idx~=fix(idx) || idx<1 || idx>dims(k)
                    error('YALMIP:InvalidSubscript','Index exceeds array dimensions.');
                end
                offset = double(idx)-1;
            end
            positions = reshape(bsxfun(@plus,positions,offset*strides(k)),[],1);
        end
        entries = X(:);
        if numel(positions)~=numel(entries)
            entries = entries(positions);
        end
        % A single selector fixes both the value and every coordinate.
        % Only the index expression needs to be integer, not its variables.
        d = binvar(numel(positions),1);
        F = (sum(d)==1);
        for k = find(active)
            coordinate = 1+mod(floor((positions-1)/strides(k)),dims(k));
            F = [F, subs{k}==coordinate'*d];
        end
        if isnumeric(entries)
            F = [F,Y==entries(:)'*d];
        else
            [U,L] = derivebounds(entries);
            F = [F, (min(L)-U).*(1-d) <= Y-entries <= (max(U)-L).*(1-d)];
        end
        varargout{1} = F;
        varargout{2} = struct('convexity','none','monotonicity','none','definiteness','none','model','integer');
        varargout{3} = [entries;vertcat(subs{active})];

    otherwise
        error('Strange type on first argument in SDPVAR/MILPSUBSREF');
end

function dims = indexDimensions(X,count)
% A final subscript spans the remaining dimensions.
dims = size(X);
dims(end+1:count) = 1;
dims = [dims(1:count-1) prod(dims(count:end))];

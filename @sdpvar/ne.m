function F = ne(X,Y)
%NE (overloaded)
%
%    F = ne(x,y)
%
%   See also SDPVAR/AND, SDPVAR/OR, BINVAR, BINARY

% Comparing a binary variable vector to a numeric pattern excludes
% that assignment. Expand a scalar pattern before locating its ones.
if ~isa(X,'sdpvar')
    [X,Y] = deal(Y,X);
end
if ~isa(Y,'sdpvar') && ~isa(Y,'double') && (isnumeric(Y) || islogical(Y))
    % Form the signed Hamming-distance coefficients in double precision.
    Y = double(Y);
end
if numel(X)==1 && numel(Y)>1
    X = repmat(X,size(Y));
elseif numel(Y)==1 && numel(X)>1
    Y = repmat(Y,size(X));
elseif ~isequal(size(X),size(Y))
    error('YALMIP:ne:SizeMismatch','Expected equal sizes or a scalar operand.');
end
X = reshape(X,[],1);
Y = reshape(Y,[],1);
binary = yalmip('binvariables');
% A binary dependency alone does not make an expression binary-valued.
if isBinaryPattern(X,binary)
    if isnumeric(Y) && all(isfinite(Y))
        if all(Y==0 | Y==1)
            F = binaryPatternCut(X,Y);
        else
            % No binary vector can equal this pattern.
            F = [];
        end
        return
    elseif isa(Y,'sdpvar') && isBinaryPattern(Y,binary)
        if numel(X)==1
            F = (X+Y == 1);
            if islogical(F) && F
                % A bit always differs from its complement.
                F = [];
            end
        else
            % min(x+y,2-x-y) is the binary mismatch indicator.
            mismatch = sdpvar(numel(X),1);
            F = [mismatch<=X+Y, mismatch<=2-X-Y, sum(mismatch)>=1];
        end
        return
    end
end

D = X-Y;
if isnumeric(D)
    if any(D~=0)
        F = [];
    else
        z = sdpvar(1);
        F = [z>=1,z<=0];
    end
    return
end
% Integer-affine differences have a unit gap. Remove a common scale
% first, so that e.g. .01*b ~= .01*c is equivalent to b ~= c.
gap = .5;
if all(ismember(getvariables(D),yalmip('quantvariables')))
    B = getbase(D);
    [r,~,v] = find(B);
    if all(v==fix(v))
        gap = 1;
    else
        r = r(:);
        v = v(:);
        step = accumarray(r,abs(v),[numel(D) 1],@min,1);
        normalized = v./step(r);
        fractional = abs(normalized-round(normalized))>4*eps(normalized);
        exact = accumarray(r,fractional | ~isfinite(normalized),[numel(D) 1])==0;
        % The smallest weight need not divide every other coefficient.
        % Look for a common unit before enumerating binary assignments.
        for i = find(~exact)'
            unit = discreteCommonUnit(nonzeros(B(i,:)));
            if unit>0
                step(i) = unit;
                exact(i) = true;
            end
        end
        % Small binary rows with unrelated units can use the actual gap.
        % Limit the work to at most 1024 values per row.
        if any(~exact) && all(ismember(getvariables(D),binary))
            for i = find(~exact & sum(B(:,2:end)~=0,2)<=10)'
                values = full(B(i,1));
                weights = nonzeros(B(i,2:end));
                for a = weights'
                    values = [values values+a];
                end
                % Decimal equalities such as .1+.2=.3 can leave a
                % roundoff residual. Do not divide by that residual.
                tolerance = (numel(weights)+1)*eps(full(sum(abs(B(i,:)))));
                gaps = abs(values(abs(values)>tolerance));
                if ~isempty(gaps)
                    step(i) = min(gaps);
                    exact(i) = true;
                end
            end
        end
        if any(~exact)
            error('YALMIP:ne:UnknownDiscreteGap', ...
                'Cannot determine a nonzero gap for this discrete disequality. Express its coefficients in common integer units.');
        end
        D = D./step;
        gap = 1;
    end
end
less = binvar(numel(D),1);
larger = binvar(numel(D),1);
if all(ismember(getvariables(D),yalmip('intvariables')))
    % Integer vectors exclude one assignment.
    different = (sum(less)+sum(larger)>=1);
else
    % A vector of compound expressions is compared entry by entry.
    different = (less+larger>=1);
end
F = [implies(less,D<=-gap), implies(larger,D>=gap), different];

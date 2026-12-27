function F = replace(F,X,W,expand)
%REPLACE        Substitutes variables in a constraint
%
%Z = REPLACE(F,X,W)  Replaces any occurence of the SDPVAR object Y 
%                    in the SDPVAR object X with the double W
%
% Example
%  x = sdpvar(1,1);
%  t = sdpvar(1,1);
%  F = [1+t;1+x+t] >= 0;
%  F = replace(F,x,2) generates the constraint [1+t;3+t] >= 0

if nargin<4
    expand = 1;
end

if prod(size(W)) == 1
    W = repmat(W,size(X));
end

F = flatten(F);
keep = false(1,length(F.LMIid));
sortCache = [];
for i = 1:length(F.LMIid)
    kind = F.clauses{i}.type;
    data = F.clauses{i}.data;
    declaration = kind==7 || kind==8;
    if declaration
        % INTEGER and BINARY declare each variable in the expression.
        % Substituting x in binary(2*x) must test x itself.
        data = recover(getvariables(data));
    end
    if isa(data,'sdpvar')
        [data,sortCache] = replace(data,X,W,expand,sortCache);
    else
        data = replace(data,X,W,expand);
    end
    if kind == 55
        % Complementarity Constraints, where we have a binvar in indicators
        W_indicators = W(logical(ismember(X, F.clauses{i}.extra.indicators)));
        if ~isempty(W_indicators) && ~all(ismember(depends(W_indicators),yalmip('binvariables')))
            error('Complementarity constraints indicators can only be replaced with binary variables');
        end
        [F.clauses{i}.extra.indicators,sortCache] = replace(F.clauses{i}.extra.indicators,X,W,expand,sortCache);
    end
    if isempty(data)
        continue
    end
    if isa(data,'double')
        violation = violatedConstant(kind,data);
    elseif declaration
        % A partial substitution can leave fixed and free entries together.
        B = getbase(data);
        fixed = ~any(B(:,2:end),2);
        violation = any(fixed) && violatedConstant(kind,B(fixed,1));
    else
        violation = false;
    end
    if violation
        % Keep a symbolic contradiction so optimize can return its
        % ordinary infeasibility diagnostic, even for an empty model.
        z = sdpvar(1);
        F = lmi([z;-z-1]>=0);
        return
    end
    F.clauses{i}.data = data;
    keep(i) = ~isa(data,'double');
end

F.clauses = F.clauses(keep);

% Get new identifiers
F.LMIid = [];
for i = 1:length(F.clauses)
    F.LMIid = [F.LMIid yalmip('lmiid')];
end

function violated = violatedConstant(type,data)
switch type
    case 1
        S = full((data+data')/2);
        % Scale the diagonal before testing eigenvalues so a large
        % unrelated diagonal entry cannot mask an indefinite block.
        d = diag(S);
        if any(d<0) || nnz(S(d==0,:))
            violated = true;
        elseif any(d)
            D = sqrt(d(d>0));
            S = S(d>0,d>0)./(D*D');
            violated = min(eig(S)) < -size(S,1)*eps(norm(S,inf));
        else
            violated = false;
        end
    case 2
        violated = any(data(:)<0);
    case 3
        violated = any(data(:)~=0);
    case {4,54}
        if type==4
            data = data(:);
        end
        violated = false;
        for i = 1:size(data,2)
            if data(1,i)<norm(data(2:end,i))
                violated = true;
                return
            end
        end
    case 5
        violated = data(1)<0 || data(2)<0 || ...
            norm(data(3:end))>sqrt(2)*sqrt(data(1))*sqrt(data(2));
    case 7
        violated = ~isreal(data) || any(~isfinite(data(:)) | data(:)~=round(data(:)));
    case 8
        violated = any(data(:)~=0 & data(:)~=1);
    case {20,21,22,58}
        violated = ~(coneResidual(type,data)>=0);
    otherwise
        violated = false;
end

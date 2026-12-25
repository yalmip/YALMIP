function model = normalizeGurobiSemiVariables(model,semicont)
% Represent a negative semicontinuous interval by its positive reflection.
% Recovery uses absolute solver column numbers, including after elimination.
negative = semicont(model.ub(semicont)<0);
model.NegativeSemiVar = negative;
if isempty(negative)
    return
end
lb = model.lb(negative);
model.lb(negative) = -model.ub(negative);
model.ub(negative) = -lb;
model.obj(negative) = -model.obj(negative);
if ~isempty(model.A)
    model.A(:,negative) = -model.A(:,negative);
end
if isfield(model,'start') && ~isempty(model.start)
    model.start(negative) = -model.start(negative);
end
n = numel(model.obj);
signs = ones(n,1);
signs(negative) = -1;
S = spdiags(signs,0,n,n);
model.Q = S*model.Q*S;
if isfield(model,'quadcon')
    for i = 1:numel(model.quadcon)
        model.quadcon(i).Qc = S*model.quadcon(i).Qc*S;
        model.quadcon(i).q = S*model.quadcon(i).q;
    end
end

% General constraints refer directly to columns. Give affected arguments
% and results a signed copy tied to the reflected variable by an equality.
fields = fieldnames(model);
fields = fields(strncmp(fields,'gencon',6));
copies = zeros(n,1);
count = 0;
for i = 1:numel(fields)
    items = model.(fields{i});
    for j = 1:numel(items)
        for key = {'xvar','yvar'}
            k = items(j).(key{1});
            if signs(k)<0
                if copies(k)==0
                    count = count+1;
                    copies(k) = n+count;
                end
                items(j).(key{1}) = copies(k);
            end
        end
    end
    model.(fields{i}) = items;
end
if count>0
    k = find(copies);
    cols = copies(k);
    model.A = [model.A sparse(size(model.A,1),count); ...
        sparse(cols-n,k,1,count,n) speye(count)];
    model.rhs = [model.rhs;zeros(count,1)];
    model.sense = [model.sense;repmat('=',count,1)];
    model.lb(cols,1) = -model.ub(k);
    model.ub(cols,1) = 0;
    model.vtype(cols,1) = 'C';
    model.obj(cols,1) = 0;
    model.Q(n+count,n+count) = 0;
    if isfield(model,'start') && ~isempty(model.start)
        model.start(cols,1) = -model.start(k);
    end
    if isfield(model,'quadcon')
        for i = 1:numel(model.quadcon)
            model.quadcon(i).Qc(n+count,n+count) = 0;
            model.quadcon(i).q(n+count,1) = 0;
        end
    end
end

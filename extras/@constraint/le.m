function F = le(X,Y)
% Internal class for constraint lists

append = isa(X,'constraint');
if append
    try
        Z = Y - X.List{end};
    catch err
        % Retain the vector fallback only for two-dimensional operands.
        if ndims(X.List{end})>2 || ndims(Y)>2
            rethrow(err)
        end
        Y = reshape(Y,[],1);
        Z = Y - X.List{end};
    end
    F = X;
    F.List{end+1} = '<=';
    F.List{end+1} = Y;
else
    try
        Z = Y.List{1} - X;
    catch err
        if ndims(X)>2 || ndims(Y.List{1})>2
            rethrow(err)
        end
        X = reshape(X,[],1);
        Z = Y.List{1} - X;
    end
    F = Y;
    F.List = {X,'<=',F.List{:}};
end

if ~strcmp(class(Z),'sdpvar')
    Z = normalizeChainLink(Z);
    if isempty(Z)
        return
    end
end
if append
    F.Evaluated{end+1} = Z;
    F.ConstraintID(end+1) = yalmip('ConstraintID');
    F.strict(end+1) = 0;
else
    F.Evaluated = {Z,F.Evaluated{:}};
    F.ConstraintID = [yalmip('ConstraintID') F.ConstraintID];
    F.strict = [0 F.strict];
end



function y = evaluateLogic(name,args)
% Evaluate the scalar inputs of a logical operator, including N-ary calls.
x = [args{:}];
if any(isnan(x))
    y = NaN;
elseif strcmp(name,'xor')
    y = mod(nnz(x),2);
elseif strcmp(name,'and')
    y = all(x);
else
    y = any(x);
end

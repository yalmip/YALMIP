function F = exclude(X,Y)
%EXCLUDE Excludes a binary solution
%
%    F = exclude(X,value)
%
%EXCLUDE is used to avoid a particular binary solution. This can be used
% to repeatedly solve MILP problems while exluding all past solutions
%
% A = randn(30,15);
% b = 25*rand(30,1);
% c = randn(15,1);
% x = binvar(15,1);
% Model = A*x <= b;
% sol = solvesdp(Model,c'*x);
% while sol.problem == 0
%    Model = [Model, exclude(x,double(x))];
%    sol = solvesdp(Model,c'*x);
% end

if ~isa(X,'sdpvar') || ~(isnumeric(Y) || islogical(Y)) || ~all(Y(:)==0 | Y(:)==1)
    error('YALMIP:exclude:NotBinary','EXCLUDE requires binary variables and binary data.');
end
if ~isequal(size(X),size(Y))
    error('YALMIP:exclude:DimensionMismatch','Dimension mismatch in EXCLUDE.');
end

if ~isBinaryPattern(X,yalmip('binvariables'))
    error('YALMIP:exclude:NotBinary','EXCLUDE requires a binary expression in every entry.');
end
F = binaryPatternCut(reshape(X,[],1),double(Y(:)));

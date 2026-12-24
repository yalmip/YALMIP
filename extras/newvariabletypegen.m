function newvariabletype = newvariabletypegen(newmt)
% Repeated logical assignments to a sparse row insert entries into
% separate columns. Classify in a dense vector and compress only once.
newvariabletype = zeros(1,size(newmt,1));
total = sum(newmt,2);
nonlinear = ~(total==1 & sum(newmt~=0,2)==1);
if any(nonlinear)
    newvariabletype(nonlinear) = 3;
    quadratic = total==2;
    newvariabletype(quadratic) = 2;
    bilinear = max(newmt,[],2)<=1;
    newvariabletype(bilinear & quadratic) = 1;
    signomial = any(0>newmt,2) | any(newmt-fix(newmt),2);
    newvariabletype(signomial) = 4;
end
newvariabletype = sparse(newvariabletype);

function monom = recovermonoms(newton_m,x)
%RECOVERMONOMS Internal function used in SOS programs

if size(newton_m,1)==1 & nnz(newton_m)==0
    monom = 1;
    return
end

% Match complete exponent rows. Distinct monomials can have the same
% floating-point lookup key, including after a partial substitution.
[mt,types,hashes,hash] = yalmip('monomtable');
n = size(newton_m,1);
powers = spalloc(n,size(mt,2),nnz(newton_m));
powers(:,x.lmi_variables) = newton_m;
keys = powers*hash;
[ids,keep] = matchMonomialRows(mt,hashes,powers,keys);
if ~isempty(keep)
    added = powers(keep,:);
    yalmip('setmonomtable',[mt;added],[types newvariabletypegen(added)],...
        [hashes;keys(keep)],hash);
end

% ID zero is a constant. Repeated monomials share a basis column.
active = ids~=0;
[variables,~,index] = unique(ids(active));
columns = ones(n,1);
columns(active) = 1+index;
monom = x;
monom.dim = [n 1];
monom.lmi_variables = variables(:)';
monom.basis = sparse((1:n)',columns,ones(n,1),n,1+numel(variables));



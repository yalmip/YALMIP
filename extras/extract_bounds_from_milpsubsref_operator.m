function LU = extract_bounds_from_milpsubsref_operator(LU,extstruct,extvariables,i)
arg = extstruct(i).arg{1};
epi = getvariables(extstruct(i).var);
if isnumeric(arg)
    m = arg(:);
    M = m;
    unbounded = false;
else
    [M,m,unbounded] = derivebounds(arg(:),LU);
end
% setupBounds visits the global operator registry. An unused reference
% must never constrain its index in another model. The selector equations
% in milpsubsref enforce the index range for active references.
if ~unbounded
    LU(epi,1) = max(LU(epi,1),min(m));
    LU(epi,2) = min(LU(epi,2),max(M));
end

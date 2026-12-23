function P = loadobj(P)
if isstruct(P),
    P = class(P,'optimizer');
end
if ~isfield(P.input,'layout')
    % Objects saved before structured input validation only store masks.
    P.input.layout = cell(size(P.mask));
end

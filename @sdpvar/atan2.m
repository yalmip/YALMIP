function z = atan2(y,x)
%ATAN2 One two-argument callback per element, with singleton expansion.
sy = size(y);
sx = size(x);
if any(sy~=sx & sy~=1 & sx~=1)
    error('Matrix dimensions must agree.');
end
dims = sy;
dims(sy==1) = sx(sy==1);
if any(dims==0)
    z = zeros(dims);
    return
end
if ~isequal(sy,dims)
    y = repmat(y,dims./sy);
end
if ~isequal(sx,dims)
    x = repmat(x,dims./sx);
end
angles = cell(prod(dims),1);
for k = 1:numel(angles)
    pair = [extsubsref(y,k) extsubsref(x,k)];
    if isa(pair,'sdpvar')
        angles{k} = yalmip('define','atan2_internal',pair);
    else
        angles{k} = atan2(pair(1),pair(2));
    end
end
z = reshape(vertcat(angles{:}),dims);

function assign(X,value,ls)
%Obsolete, see WARMSTART
if nargin < 3
    ls = 0;
end
warmstart(X,value,ls);

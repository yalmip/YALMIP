function reDeclareForBinaryMax(y,X);
vX = getvariables(X);
vB = yalmip('binvariables');
if isempty(vB)
    return
end
B = getbase(X);
if numel(y)>1
    % In max(A,B) each column of X is an independent pair. A variable
    % can occur in several pairs, and some pairs may be continuous.
    binary = [false ismember(vX,vB)];
    simple = sum(spones(B),2)==1 & sum(B(:,binary),2)==1;
    pairs = all(reshape(simple,size(X)),1);
    if any(pairs)
        yalmip('setbinvariables',[vB getvariables(y(pairs))]);
    end
    return
end
if all(ismember(vX,vB))
    if all(B(:,1)==0)
        if is(X,'lpcone') | is(X,'sdpcone')
            yalmip('setbinvariables',[vB getvariables(y)]);
        end
    end
end

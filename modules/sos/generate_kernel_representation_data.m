function [A,b] = generate_kernel_representation_data(N,N_unique,exponent_m2,exponent_p,p,options,p_base_parametric,ParametricIndicies,MonomIndicies,FirstRun)

persistent saveData

exponent_p_parametric = exponent_p(:,ParametricIndicies);
exponent_p_monoms = exponent_p(:,MonomIndicies);
pcoeffs = getbase(p);
if any(exponent_p_monoms(1,:))
    pcoeffs=pcoeffs(:,2:end); % No constant term in p
end
b = [];

parametric = full((~isempty(ParametricIndicies) & any(any(exponent_p_parametric))));

% Reuse the Gram matrix map only for the same blocks and product order.
reuse = options.sos.reuse && ~FirstRun && ~isempty(saveData) && ...
    isequal(saveData.N,N) && isequal(saveData.N_unique,N_unique) && ...
    isequal(saveData.exponent_m2,exponent_m2);
n = cellfun(@(block) size(block,1),N);
if size(exponent_m2{1},2)==2
    % No monomial variables, only parameters.
    ind = sparse(1);
    allj = 1:size(exponent_p_monoms,1);
else
    % Number each distinct exponent row once. The leading N_unique rows
    % give the equation order, followed by any terms present only in p.
    count = size(N_unique,1);
    powers = {sparse(N_unique(:,3:end));sparse(exponent_p_monoms)};
    if ~reuse
        for k = 1:numel(N)
            if ~isempty(exponent_m2{k})
                powers{end+1,1} = sparse(exponent_m2{k}(:,3:end));
            end
        end
    end
    powers = vertcat(powers{:});
    [representatives,group] = groupRowsByKey(powers,powers*randn(size(powers,2),1));
    numEquations = numel(representatives);
    pRows = count+(1:size(exponent_p_monoms,1));
    if reuse
        ind = saveData.ind;
    else
        % A product of entries i,j contributes to column i+(j-1)*n.
        columns = zeros(size(powers,1)-count-numel(pRows),1);
        offset = 0;
        start = 0;
        for k = 1:numel(N)
            block = exponent_m2{k};
            if ~isempty(block)
                columns(offset+(1:size(block,1))) = start+block(:,1)+(block(:,2)-1)*n(k);
                offset = offset+size(block,1);
            end
            start = start+n(k)^2;
        end
        productRows = group(count+numel(pRows)+1:end);
        ind = sparse(productRows,columns,1,count,start);
        saveData.N = N;
        saveData.N_unique = N_unique;
        saveData.exponent_m2 = exponent_m2;
        saveData.ind = ind;
    end
    if numEquations>count
        % A term missing from the Gram products imposes 0 = coefficient.
        ind(numEquations,end) = 0;
    end
    % Multiple parameter terms may contribute to one coefficient.
    [rows,order] = sort(group(pRows));
    rows = rows(:);
    counts = accumarray(rows,1,[numEquations 1]);
    offsets = cumsum(counts)-counts;
    positions = (1:numel(rows))'-offsets(rows);
    allj = zeros(numEquations,max(counts));
    allj(rows+(positions-1)*numEquations) = order;
end

matrixSOSsize = length(p);
if parametric
    % Inconsistent behaviour in MATLAB
    if size(allj,1)==1
        uu = [0;p_base_parametric];
        b = sum(uu(allj+1))';
    else
        b = [];
        for i = 1:matrixSOSsize
            for j = i:matrixSOSsize
                if i~=j
                    uu = [0;2*p_base_parametric(:,(i-1)*matrixSOSsize+j)];
                else
                    uu = [0;p_base_parametric(:,(i-1)*matrixSOSsize+j)];
                end
                b = [b sum(uu(allj+1),2)'];
            end
        end
    end
else
    if matrixSOSsize == 1
        uu = [zeros(size(pcoeffs,1),1) pcoeffs]';
        b = sum(uu(allj+1,:),2)';
    else
        b = [];
        for i = 1:matrixSOSsize
            for j = i:matrixSOSsize
                if i~=j
                    uu = [0;2*pcoeffs((i-1)*matrixSOSsize+j,:)'];
                else
                    uu = [0;pcoeffs((i-1)*matrixSOSsize+j,:)'];
                end
                b = [b;sum(uu(allj+1,:),2)'];
            end
        end
    end
    % uu = [0;pcoeffs(:)];
    % b = sum(uu(allj+1),2)';
end

b = b';
dualbase = ind;

j = 1;
A = cell(size(N,1),1);
for k = 1:size(N,1)
    if matrixSOSsize==1
        A{k} = dualbase(:,j:j+n(k)^2-1);
    else
        % Quick fix for matrix SOS case, should be optimized
        A{k} = inflate(dualbase(:,j:j+n(k)^2-1),matrixSOSsize,n(k));
    end
    j = j + n(k)^2;
end
b = b(:);



function newAi = inflate(Ai,matrixSOSsize,n);
% Quick fix for matrix SOS case, should be optimized
newAi = [];
newAi = [];
newAj = [];
newAk = [];
top = 1;
for i = 1:matrixSOSsize
    for r = i:matrixSOSsize
        for m = 1:size(Ai,1)
            ai = reshape(Ai(m,:),n,n);
            
            if 1
              %  V = spalloc(matrixSOSsize,matrixSOSsize,2);
              %  V(i,r)=1;
              %  V(r,i)=1;
              %  aii = kron(V,ai);
              %  aii = aii(:);
              %  [ii,jj,kk] = find(aii);
              % newAj = [newAj ii(:)'];
              %  newAi = [newAi repmat(top,1,length(ii))];
              %  newAk = [newAk kk(:)'];
                [dnewAj,dnewAi,dnewAk] = inflatelocal(ai,matrixSOSsize,r,i,top);
                newAj = [newAj dnewAj];
                newAi = [newAi dnewAi];
                newAk = [newAk dnewAk];
                % newAi = [newAi;ai(:)'];
            else
                 [dnewAjC,dnewAiC,dnewAkC] = inflatelocal(ai,matrixSOSsize,r,i,top);
                 [dnewAj,dnewAi,dnewAk] = inflatelocalnew(ai,matrixSOSsize,r,i,top,n);
                 AA=reshape(full(sparse(dnewAi*0+1,dnewAj,dnewAk,1,(matrixSOSsize*n)^2)),n*matrixSOSsize,[]);
                 AA2=reshape(full(sparse(dnewAiC*0+1,dnewAjC,dnewAkC,1,(matrixSOSsize*n)^2)),n*matrixSOSsize,[]);
                 
                 if norm(AA-AA2)>0
                     1
                 end
              
              
                newAj = [newAj dnewAj];
                newAi = [newAi dnewAi];
                newAk = [newAk dnewAk];
%                 
%                 [ii,jj,kk] = find(ai-diag(diag(ai)));
%                 iii = [(i-1)*n+ii;(r-1)*n+jj]
%                 jjj = [(r-1)*n+jj;(i-1)*n+ii]
%                 kkk = [kk;kk];
%                 indexi = repmat(top,1,length(iii));
%                 index = iii+(jjj-1)*matrixSOSsize*n
%                 newAj = [newAj index(:)'];
%                 newAi = [newAi indexi];
%                 newAk = [newAk kkk(:)'];
%                 
%                 [ii,jj,kk] = find(diag(diag(ai)));
%                 iii = [(i-1)*n+ii]
%                 jjj = [(r-1)*n+jj]
%                 kkk = [kk];
%                 indexi = repmat(top,1,length(iii));
%                 index = iii+(jjj-1)*matrixSOSsize*n
%                 newAj = [newAj index(:)'];
%                 newAi = [newAi indexi];
%                 newAk = [newAk kkk(:)'];
            end
            
            %sparse(indexi,index,kkk,1,(n*nA)^2)
            
            top = top+1;
        end
    end
end
newAi = sparse(newAi,newAj,newAk,top-1,(matrixSOSsize*n)^2);


function [Z,Q1,R] = sparsenull(A)

[Q,R] = qr(A');
n = max(find(sum(abs(R),2)));
Q1 = Q(:,1:n);
R = R(1:n,:);
Z = Q(:,n+1:end); % New basis


 function [dnewAj,dnewAi,dnewAk] = inflatelocal(ai,matrixSOSsize,r,i,top)
        V = spalloc(matrixSOSsize,matrixSOSsize,2);
        V(i,r)=1;
        V(r,i)=1;
        aii = kron(V,ai);
        aii = aii(:);
        [ii,jj,kk] = find(aii);
        
        dnewAj = ii(:)';
        dnewAi = repmat(top,1,length(ii));
        dnewAk = kk(:)';
        % newAi = [newAi;ai(:)'];
        
        
        
     function [dnewAj,dnewAi,dnewAk] = inflatelocalnew(ai,matrixSOSsize,r,i,top,n)
         
         if r==i
             [ii,jj,kk] = find(ai-diag(diag(ai)));
         else
             [ii,jj,kk] = find(ai);
         end               
         iii = [(i-1)*n+ii;(r-1)*n+jj];
         jjj = [(r-1)*n+jj;(i-1)*n+ii];
         kkk = [kk;kk];
         indexi = repmat(top,1,length(iii));
         index = iii+(jjj-1)*matrixSOSsize*n;
         dnewAj = [ index(:)'];
         dnewAi = [ indexi];
         dnewAk = [ kkk(:)'];
         
         [ii,jj,kk] = find(diag(diag(ai)));
         iii = [(i-1)*n+ii];
         jjj = [(r-1)*n+jj];
         kkk = [kk];
         indexi = repmat(top,1,length(iii));
         index = iii+(jjj-1)*matrixSOSsize*n;
         dnewAj = [dnewAj index(:)'];
         dnewAi = [dnewAi indexi];
         dnewAk = [dnewAk kkk(:)'];

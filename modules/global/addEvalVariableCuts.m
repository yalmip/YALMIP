function pcut = addEvalVariableCuts(p)

pcut = p;
if ~isempty(p.evalMap)
    pcut = emptyNumericalModel;
    for i = 1:length(p.evalMap)
        y = p.evalVariables(i);
        x = p.evalMap{i}.variableIndex;
        xL = p.lb(x);
        xU = p.ub(x);
        
        % Generate a convex hull polytope
        if any(xL<xU) && all(xL<=xU)
            % If there is no convex hull method available, we might
            % generate one if we are in a a region where convexity is known
            if isempty(p.evalMap{i}.properties.convexhull)
                p.evalMap{i}.properties.convexhull = createConvexHullMethod(p.evalMap{i},xL,xU);
                remove_auto_generated_convexhull = 1;
            else
                remove_auto_generated_convexhull = 0;
            end
            if ~isempty(p.evalMap{i}.properties.convexhull)
                % A convex hull generator function is available!
                % Might be able to reuse hull from last run node
                if isfield(p.evalMap{i},'oldhull') && isequal(p.evalMap{i}.oldhull.xL,xL) && isequal(p.evalMap{i}.oldhull.xU,xU)
                    [Ax,Ay,b,K] = getOldHull(p,i);
                else
                    [Ax,Ay,b,K,p] = updateHull(xL,xU,p,i);
                end
                if remove_auto_generated_convexhull
                    p.evalMap{i}.properties.convexhull = [];
                end
            else
                % A hull of finitely many samples can exclude feasible
                % points on the graph between samples.
                continue
            end
            if ~isempty(b)
                F_structemp = zeros(size(b,1),length(p.c)+1);
                F_structemp(:,1+y) = -Ay;
                if numel(x)>1 && numel(unique(x))<numel(x)
                    % Repeated arguments contribute to the same column.
                    for j = 1:numel(x)
                        F_structemp(:,1+x(j)) = F_structemp(:,1+x(j))-Ax(:,j);
                    end
                else
                    F_structemp(:,1+x) = -Ax;
                end
                F_structemp(:,1) = b;
                localModel = createNumericalModel(F_structemp,K);
                pcut = mergeNumericalModels(pcut,localModel);
            end
        end
    end
    
    pcut = mergeNumericalModels(p,pcut);
end

function [Ax,Ay,b,K] = getOldHull(p,i)

Ax = p.evalMap{i}.oldhull.Ax;
Ay = p.evalMap{i}.oldhull.Ay;
b = p.evalMap{i}.oldhull.b;
K = p.evalMap{i}.oldhull.K;

function [Ax,Ay,b,K,p] = updateHull(xL,xU,p,i)

if strcmpi(p.evalMap{i}.fcn,'blackbox')
    [Ax,Ay,b,K]=feval(p.evalMap{i}.properties.convexhull,xL,xU);
else
    [Ax,Ay,b,K]=feval(p.evalMap{i}.properties.convexhull,xL,xU, p.evalMap{i}.arg{2:end-1});
end
if ~isempty(b)
    rows = [Ax Ay b];
    invalid = any(~isfinite(rows) | imag(rows)~=0,2);
    % LINPROG rejects coefficients >= 1e15. Scale the entire row by
    % a power of two, leaving headroom for repeated arguments. If a
    % term would disappear at LP precision, omit this optional cut.
    largest = max(abs([Ax Ay]),[],2);
    large = largest>1e14 & ~invalid;
    if any(large)
        scale = 2.^floor(log2(1e14./largest(large)));
        Ax(large,:) = bsxfun(@times,Ax(large,:),scale);
        Ay(large,:) = bsxfun(@times,Ay(large,:),scale);
        b(large) = b(large).*scale;
        scaled = [Ax(large,:) Ay(large,:)];
        invalid(large) = any(abs(scaled)<sqrt(eps) & rows(large,1:end-1)~=0,2);
    end
    removeThese = find(invalid);
    if any(removeThese)
        Ax(removeThese,:) = [];
        Ay(removeThese,:) = [];
        b(removeThese) = [];
        K.l = K.l - nnz(removeThese > K.f);
        K.f = K.f - nnz(removeThese <= K.f);
    end
end
p = saveOldHull(xL,xU,Ax,Ay,b,K,p,i);

function p = saveOldHull(xL,xU,Ax,Ay,b,K,p,i)
p.evalMap{i}.oldhull.xL = xL;
p.evalMap{i}.oldhull.xU = xU;
p.evalMap{i}.oldhull.Ax = Ax;
p.evalMap{i}.oldhull.Ay = Ay;
p.evalMap{i}.oldhull.b = b;
p.evalMap{i}.oldhull.K = K;


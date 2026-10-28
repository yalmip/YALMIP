function p = detect_sdpmonotonicity(p)
p.sdpmonotinicity = [];
if p.options.cutsdp.nodefix && any(p.K.s)
    top = startofSDPCone(p.K);
    for i=1:length(p.K.s)
        n=p.K.s(i);
        for j=1:size(p.F_struc,2)-1
            X=full(reshape(p.F_struc(top:top+n^2-1,j+1),p.K.s(i),p.K.s(i)));
            X=(X+X')/2;
            v=real(eig(X));
            if ~any(X(:))
                sdpmonotinicity(i,j)=0;
            elseif all(v>=0)
                sdpmonotinicity(i,j)=-1;
            elseif all(v<=0)
                sdpmonotinicity(i,j)=1;
            else
                sdpmonotinicity(i,j)=nan;
            end
        end
        top=top+n^2;
    end
    % A fixing direction must be valid in every SDP block. A zero
    % coefficient matrix allows either direction.
    p.sdpmonotinicity = nan(1,size(p.F_struc,2)-1);
    for j=1:size(p.F_struc,2)-1
        blocks = sdpmonotinicity(:,j);
        zero = blocks == 0;
        if all(blocks == -1 | zero)
            p.sdpmonotinicity(j) = -1;
        elseif all(blocks == 1 | zero)
            p.sdpmonotinicity(j) = 1;
        end
    end
else
    sdpmonotinicity=[];
end

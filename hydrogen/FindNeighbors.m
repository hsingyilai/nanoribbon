function [neighbors] = FindNeighbors(orbitals)
%find nearest neighbors
[m,~]=size(orbitals);
neighbors=zeros(m,12);
for i=1:m
    count=1;
    x1=orbitals(i,1);
    y1=orbitals(i,2);
    for j=1:m
        x2=orbitals(j,1);
        y2=orbitals(j,2);
        d=sqrt((x1-x2)^2+(y1-y2)^2);
        if d<1.3
            neighbors(i,count)=j;
            count=count+1;
        end
    end
end
end


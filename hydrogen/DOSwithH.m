function DOSwithH(orbitals,neighbors,eignV,n,dotsize)
%plot the DOS on atom's using the imformation in orbitals
%plot the atoms
[m,~]=size(orbitals);
hold on
for i=1:m
    for j=1:12
        k=neighbors(i,j);
        if k~=0
            if orbitals(i,3)==4
                plot([orbitals(i,1),orbitals(k,1)],[orbitals(i,2),orbitals(k,2)],'-b');
            else
                if orbitals(k,3)==4
                    plot([orbitals(i,1),orbitals(k,1)],[orbitals(i,2),orbitals(k,2)],'-b');
                else
                    plot([orbitals(i,1),orbitals(k,1)],[orbitals(i,2),orbitals(k,2)],'-k');
                end
            end
        end
    end
end

%plot DOS
A=sum(abs(eignV(:,n)).^2);
for i=1:m
    plot(orbitals(i,1),orbitals(i,2),'or','MarkerSize',abs(eignV(i,n)).^2/A*dotsize,'MarkerFace','r');
end
hold off
xmax=max(orbitals(:,1));
xmin=min(orbitals(:,1));
ymax=max(orbitals(:,2));
ymin=min(orbitals(:,2));
axis([xmin-1,xmax+1,ymin-1,ymax+1]);
pbaspect([xmax-xmin+2,ymax-ymin+2,1]);
end


%calculate the density of states of graphene with 4 orbitals

%computational detail
N=6;  %seperate each side into 2^N triangles
step=200; %steps of scanning energy
db1a=[4*pi/3/sqrt(3)/2^N,0];
db2a=[2*pi/3/sqrt(3)/2^N,2*pi/3/2^N];
rho=zeros(step,1); %density of state

e=0; %target energy
ue=zeros(step,1);

for m=1:step
    e=-20+50*(m-1)/(step-1);
    ue(m)=e;
    for j=1:2^N
        for i=1:2^N-j
            [EA,EB,EC,ED] = EABCD(i,j,db1a,db2a);
            %ABC part
            for n=1:8 %add up eight bands
                E=sort([EA(n);EB(n);EC(n)]);
                if e<E(1)
                else
                    if e<E(2)
                        rho(m)=rho(m)+1/2^(2*N)*2*(e-E(1))/(E(2)-E(1))/(E(3)-E(1));
                    else
                        if e<E(3)
                            rho(m)=rho(m)+1/2^(2*N)*-2*(e-E(3))/(E(3)-E(2))/(E(3)-E(1));
                        end
                    end
                end
            end
            %BCD part
            for n=1:8 %add up eight bands
                E=sort([EB(n);EC(n);ED(n)]);
                if e<E(1)
                else
                    if e<E(2)
                        rho(m)=rho(m)+1/2^(2*N)*2*(e-E(1))/(E(2)-E(1))/(E(3)-E(1));
                    else
                        if e<E(3)
                            rho(m)=rho(m)+1/2^(2*N)*-2*(e-E(3))/(E(3)-E(2))/(E(3)-E(1));
                        end
                    end
                end
            end
        end
        %the last triangle
        [EA,EB,EC,~] = EABCD(2^N,j,db1a,db2a);
        %ABC part
        for n=1:8 %add up eight bands
            E=sort([EA(n);EB(n);EC(n)]);
            if e<E(1)
            else
                if e<E(2)
                    rho(m)=rho(m)+1/2^(2*N)*2*(e-E(1))/(E(2)-E(1))/(E(3)-E(1));
                else
                    if e<E(3)
                        rho(m)=rho(m)+1/2^(2*N)*-2*(e-E(3))/(E(3)-E(2))/(E(3)-E(1));
                    end
                end
            end
        end
    end
end
plot(ue,6*rho,'LineWidth',1.5);
axis([-inf,inf,-inf,inf]);
box on
ax=gca;
set(ax,'FontSize',20,'LineWidth',1.5);
title('Graphene','FontSize', 24);
ylabel('Density of States','FontSize',22);
xlabel('Energy (eV)','FontSize',22);
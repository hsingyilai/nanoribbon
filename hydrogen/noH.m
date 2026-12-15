%remove all hydrogen atoms
%key in the imformation of orbitals
N=10; %amount of cells
[orbitals] = OwithH(N); %key in the imformation of orbitals

%remove all hydrogen
[m,~]=size(orbitals);
count=0;
newO=zeros(m,3);
for i=1:m
    if orbitals(i,3)~=4
        newO(count+1,:)=orbitals(i,:);
        count=count+1;
    end
end
orbitals=newO(1:count,:);

[neighbors] = FindNeighbors(orbitals);

%parameters
eCs=-10.3;
eCp=0;
eHs=-0.5;
tCsso=-7.2;
tCspo=7.1;
tCppo=6.8;
tCppp=-3;
tHsso=-6.9;
tHspo=7.3;

%construct Hamitonian
[m,~]=size(orbitals);
H=zeros(m);
for i=1:m
    for k=1:12
        j=neighbors(i,k);
        if j~=0
            type1=orbitals(i,3);
            type2=orbitals(j,3);
            dr=orbitals(j,1:2)-orbitals(i,1:2);
            d=sqrt(dr(1)^2+dr(2)^2);
            if d~=0
                dr=dr/d;
            end
            n=[-dr(2),dr(1)];
            if d<0.1
                if i==j
                    if type1==1
                        H(i,j)=eCs;
                    else
                        if type1==2
                            H(i,j)=eCp;
                        else
                            if type1==3
                                H(i,j)=eCp;
                            else %type1=4
                                H(i,j)=eHs;
                            end
                        end
                    end
                end
            else
                if type1==1
                    if type2==1
                        H(i,j)=tCsso;
                    else
                        if type2==2
                            H(i,j)=tCspo*dr(1);
                        else
                            if type2==3
                                H(i,j)=tCspo*dr(2);
                            else %type2=4
                                H(i,j)=tHsso;
                            end
                        end
                    end
                end
                if type1==2
                    if type2==1
                        H(i,j)=-tCspo*dr(1);
                    else
                        if type2==2
                            H(i,j)=tCppo*dr(1)^2+tCppp*n(1)^2;
                        else
                            if type2==3
                                H(i,j)=tCppo*dr(1)*dr(2)-tCppp*n(1)*n(2);
                            else %type2=4
                                H(i,j)=-tHspo*dr(1);
                            end
                        end
                    end
                else
                    if type1==3
                        if type2==1
                            H(i,j)=-tCspo*dr(2);
                        else
                            if type2==2
                                H(i,j)=tCppo*dr(1)*dr(2)-tCppp*n(1)*n(2);
                            else
                                if type2==3
                                    H(i,j)=tCppo*dr(2)^2+tCppp*n(2)^2;
                                else %type2=4
                                    H(i,j)=-tHspo*dr(2);
                                end
                            end
                        end
                    else %type1=4
                        if type2==1
                            H(i,j)=tHsso;
                        else
                            if type2==2
                                H(i,j)=tHspo*dr(1);
                            else
                                if type2==3
                                    H(i,j)=tHspo*dr(2);
                                else %type2=4
                                    H(i,j)=tHsso;
                                end
                            end
                        end
                    end
                end
            end
        end
    end
end

[eignV,D]=eig(H);
E=zeros(m,1);
for i=1:m
    E(i)=D(i,i);
end

% plot energy levels
figure;
hold on
for i=1:m
    plot([0,1],[E(i),E(i)],'r-');
end
hold off
box on
axis([-inf,inf,-inf,inf]);
ax=gca;
set(ax,'FontSize',20,'LineWidth',1.5);
title('no H','FontSize',24);
ylabel('E (eV)','FontSize',22');

%plot DOS
[~,index]=sort(abs(E));
figure;
DOSwithH(orbitals,neighbors,eignV,index(1),100);

%when N is big there will be degeneracy
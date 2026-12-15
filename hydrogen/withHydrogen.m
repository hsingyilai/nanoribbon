%test if the s px py orbitals with hydrogens work
%key in the imformation of orbitals
N=30; %amount of cells
[orbitals] = OwithH(N); %key in the imformation of orbitals
[neighbors] = FindNeighbors(orbitals); %H-H are counted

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
tHH=-0.5;

%construct Hamitonian
H=zeros(89+82*(N-2)+89);
for i=1:89+(N-2)*82+89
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
                else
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
                                        H(i,j)=tHH;   %there's bug...
                                    end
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
E=zeros(89+82*(N-2)+89,1);
for i=1:89+82*(N-2)+89
    E(i)=D(i,i);
end

% plot energy levels
figure;
hold on
for i=1:89+82*(N-2)+89
    plot([0,1],[E(i),E(i)],'r-');
end
hold off
box on
axis([-inf,inf,-inf,inf]);
ax=gca;
set(ax,'FontSize',20,'LineWidth',1.5);
title('withHydrogen','FontSize',24);
ylabel('E (eV)','FontSize',22');

%plot DOS
[sortE,index]=sort(E);
sortV=zeros(89+(N-2)*82+89);
for i=1:89+(N-2)*82+89
    sortV(:,i)=eignV(:,index(i));
end
figure;
DOSwithH(orbitals,neighbors,sortV,130,400); %749, 400

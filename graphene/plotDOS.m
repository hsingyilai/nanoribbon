%plot the DOS with energy bands with result of Graphene2
%energy band
subplot(1,2,1);
hold on
for i=1:6
    plot(E(:,i),'-b','LineWidth',1.5);
end
for i=7:8
    plot(E(:,i),'-r','LineWidth',1.5);
end
axis([-inf,inf,-20,30]);
hold off
box on
xticks([1,N+1,2*N+1,3*N+1]);
xticklabels({'\Gamma','K','M','\Gamma'});
ax=gca;
set(ax, 'XGrid', 'on','FontSize',20,'LineWidth',1.5);
ylabel('E (eV)','FontSize',22);
xlabel('Wave Vector','FontSize',22);
ax.GridColor='k';
ax.GridLineStyle='--';
ax.GridAlpha=1;

%DOS
subplot(1,2,2);
plot(6*rho,ue,'LineWidth',1.5);
axis([-inf,inf,-20,30]);
box on
ax=gca;
set(ax,'FontSize',20,'LineWidth',1.5);
xlabel('Density of States','FontSize',22);
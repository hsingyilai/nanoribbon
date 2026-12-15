function armchairhexagon(centers)
%plot armchair hexagons using their center's position
[m,~]=size(centers);
q=linspace(0,2*pi,7);
xmax=max(centers(:,1));
ymax=max(centers(:,2));
xmin=min(centers(:,1));
ymin=min(centers(:,2));
hold on
for i=1:m
    plot(centers(i,1)+cos(q),centers(i,2)+sin(q),'-k','LineWidth',2.25);
end
hold off
axis([xmin-2,xmax+2,ymin-2,ymax+2]);
pbaspect([xmax-xmin+4,ymax-ymin+4,1]);
end

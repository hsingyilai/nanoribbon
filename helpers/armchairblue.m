function armchairblue(cell)
%plot blue armchair hexagons using their center's position
[m,~]=size(cell);
q=linspace(0,2*pi,7);
hold on
for i=1:m
    plot(cell(i,1)+cos(q),cell(i,2)+sin(q),'-b','LineWidth',2.5);
end
hold off
end

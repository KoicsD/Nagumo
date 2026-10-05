function PlotMathFunction(U, Node, Nx, Nz)
    surf(reshape(Node.coords(:,1), Nx, Nz), reshape(Node.coords(:,2), Nx, Nz), reshape(U, Nx, Nz))
    xlabel('x'); ylabel('y'); zlabel('u')
    colormap(turbo); colorbar
end
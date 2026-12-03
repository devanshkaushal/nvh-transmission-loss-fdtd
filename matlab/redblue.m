function cm = redblue()
%REDBLUE  Diverging blue-white-red colormap for signed pressure fields.
n = 128; cm = [[linspace(0,1,n) ones(1,n)]' [linspace(0,1,n) linspace(1,0,n)]' [ones(1,n) linspace(1,0,n)]'];
end

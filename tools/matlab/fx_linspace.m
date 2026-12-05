c = {'sym', -0.3, 0.3, 21; 'symx', -pi/7, pi/7, 47; 'unit', 0, 1, 101; 'down', 5, -2, 8; 'flat', 1, 1, 5; ...
     'none', 0, 1, 0; 'one', 0, 1, 1; 'zero', -0, 0, 5};
for i = 1:size(c,1)
    fx_save('linspace', c{i,1}, struct('a', c{i,2}, 'b', c{i,3}, 'n', c{i,4}, 'y', linspace(c{i,2}, c{i,3}, c{i,4})));
end

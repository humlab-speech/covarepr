% getVowelSpace on synthetic observations around the reference vowels (plan M2)
rng(7);
f1 = [342 427 476 580 588 768 652 497 469 378 623 474]; f2 = [2322 2034 2089 1799 1952 1333 997 910 1122 997 1200 1379];
make = @(n, sc) [f1(mod((1:n)'-1, 12)+1)' + sc*randn(n,1), f2(mod((1:n)'-1, 12)+1)' + 2*sc*randn(n,1)];
cases = {'male', make(2400, 40), 1, 'triangle', false; 'male_poly', make(2400, 40), 1, 'polygon', false; 'male_bark', make(2400, 40), 1, 'triangle', true;
         'female', make(3000, 60) * 1.1, 0, 'triangle', false; 'child', make(3000, 60) * 1.15, 2, 'polygon', true;
         'wide', make(5000, 120), 1, 'triangle', false; 'few', make(500, 40), 1, 'triangle', false;
         'withnan', [make(2400, 40); NaN NaN; 500 NaN], 1, 'triangle', false; 'threecols', [make(2400, 40), 3000+randn(2400,1)], 1, 'triangle', false};
for i = 1:size(cases, 1)
    X = cases{i,2};
    [r, c] = getVowelSpace(X, cases{i,3}, cases{i,4}, cases{i,5});
    fx_save('vowelspace', cases{i,1}, struct('fn', 'ok', 'X', X, 'gender', cases{i,3}, 'polygon', double(strcmp(cases{i,4}, 'polygon')), 'scaling', double(cases{i,5}), 'ratio', r, 'centroids', c));
end
X = make(2400, 40);
% mode unchecked when scaling is given
[r, c] = getVowelSpace(X, 1, 'bogus', false);
fx_save('vowelspace', 'badmode_scaling', struct('fn', 'ok', 'X', X, 'gender', 1, 'polygon', 0, 'scaling', 0, 'ratio', r, 'centroids', c, 'badmode', 1));
% degenerate: all points in one cluster region collapses target vowels
X1 = repmat([600 1400], 1500, 1) + 0.01*randn(1500, 2);
try, getVowelSpace(X1, 1, 'triangle', false); fx_save('vowelspace', 'collapsed', struct('fn', 'ok')); catch e, fx_save('vowelspace', 'collapsed', struct('fn', 'error', 'message', e.message, 'X', X1, 'gender', 1, 'polygon', 0, 'scaling', 0)); end

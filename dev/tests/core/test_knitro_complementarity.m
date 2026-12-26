function tests = test_knitro_complementarity
tests = functiontests(localfunctions);
end

function testMultipleBlocks(testCase)
% Inspect the index lists at the MATLAB interface without KNITRO.
folder = testCase.applyFixture(matlab.unittest.fixtures.TemporaryFolderFixture);
fid = fopen(fullfile(folder.Folder,'knitro_nlp.m'),'w');
fprintf(fid,'function [x,f,flag,out,lambda] = knitro_nlp(~,x,~,~,~,~,~,~,~,features,~)\n');
fprintf(fid,'f = 0; flag = 0; out = features; lambda = [];\n');
fclose(fid);
testCase.applyFixture(matlab.unittest.fixtures.PathFixture(folder.Folder));
x = sdpvar(3,1);
y = sdpvar(3,1);
F = [complements(x(1)>=0,y(1)>=0),complements(y(2:3)>=0,x(2:3)>=0)];
ops = sdpsettings('solver','knitro-standard','verbose',0,'savesolveroutput',1);
[~,~,d,p] = export(F,sum(x+y),ops);
assertEmpty(testCase,d);
assertEqual(testCase,p.K.c,[1 2]);
out = callknitro(p);
verifyEqual(testCase,out.solveroutput.output.ccIndexList1,[1 5 6]);
verifyEqual(testCase,out.solveroutput.output.ccIndexList2,[4 2 3]);
end

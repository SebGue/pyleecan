path = "my_path" ;
number = my_number ;

file_in = openfile(path .. "_angle.txt", "r")
file_out = openfile(path .. "_flux.txt", "w")

for k=1,number do
	br,bt=mo_getgapb("my_name", read(file_in, "*n"));
	write(file_out, format("%.17g %.17g\n", br, bt));
end

closefile(file_in);
closefile(file_out);

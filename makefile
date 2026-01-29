OBJ=ab3d_kji.o
ab3d_kji:$(OBJ)
	cc -O2 $(OBJ) -o abcb_Sq -lm -L/export/home/duanchao/fftw3/lib -lfftw3 
ab3d_kji.o:ab3d_kji.c 
	cc -O -c ab3d_kji.c



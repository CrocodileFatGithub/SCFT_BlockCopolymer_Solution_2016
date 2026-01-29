/**********************************************************************/
/******************    ABCB written on July 6, 2016    *****************/
/*********************   Chao Duan at Fudan Univ   ********************/
/**********************************************************************/

#include<stdio.h>
#include<stdlib.h>
#include<math.h>
#include<time.h>
//#include</opt/fftw3/include/fftw3.h>
#include</export/home/duanchao/fftw3/include/fftw3.h>
#define MaxIT 1000000           //Maximum iteration steps
#define Nx 64
#define Ny 64 
#define Nz 64			//grid size

#define NyNz (Ny*Nz) 
#define NxNyNz (Nx*Ny*Nz)

#define Nxh1 (Nx/2+1)
#define Nx2 (2*Nxh1)
#define NxNyNz1 (Nz*Ny*Nxh1)

#define Pi 3.141592653589

//void initW(double *wA,double *wB);
void initW(double *wA,double *wB,double *wC,double *wD,double *wS);
void initW_Local(double *wA,double *wB,double *wC,double *wD,double *wS);

/* double freeE(double *wA,double *wB,double *phA,double *phB,
             double *eta); */
double freeE(double *wA,double *wB,double *wC,double *wD,double *wS,double *phA,double *phB,double *phC,double *phD,double *phS,
             double *eta);

/* double getConc(double *phlA,double *phlB,double phs0,double *wA,
		double *wB); */
double getConc_BCP(double *phlA,double *phlB,double *phlC,double *phlD,double phs0,
				   double *wA,double *wB,double *wC,double *wD);
double getConc_S(double *phlS,double *wS);
double getConc_Sq(double *phlS,double *wS);

void sovDifFft(double *g,double *w,double *qInt,
	        double z,int ns,int sign);
void write_ph(double *phA,double *phB,double *phC,double *phD,double *phS);
void write_W(double *wA,double *wB,double *wC,double *wD,double *wS, double *eta);

int ZDIMM, NsA, NsB, NsC, NsD, NsS, Nx1 , Ny1, Nz1;
double kx[Nx],ky[Ny],kz[Nz],*kxyz,dx,dy,dz,dx1,dy1,dz1;
double lx, ly, lz;
double hAB, hBC, hAC, hAD, hBC, hBD, hCD, fA, fB, fC, fD, ds0;		//HNA: surface field;  hAB=xN;
double c_BCP, c_S;      // concentration of block copolymer and solvent, respectively //
double hAS, hBS, hCS, hDS;
double sigm_S;
int N_BCP;
double A_rand;
int S_type;
double f_PL;  // partial local fraction

char FEname[30],phname[30],Wname[30];

int main(int argc, char **argv)
{
	double *wA,*wB,*wC,*wD,*wS,*eta,*phA,*phB,*phC,*phD,*phS;
	double e1,e2,e3,e4,e5,e6;
	double rjk,yj,zk;
	int i,j,k,in,iseed=-3; //local_x_starti;
	long ijk;
	FILE *fp;
	time_t ts;
	iseed=time(&ts);
	srand48(iseed);

	wA=(double *)malloc(sizeof(double)*NxNyNz);
	wB=(double *)malloc(sizeof(double)*NxNyNz);
	wC=(double *)malloc(sizeof(double)*NxNyNz);
	wD=(double *)malloc(sizeof(double)*NxNyNz);
	wS=(double *)malloc(sizeof(double)*NxNyNz);
	phA=(double *)malloc(sizeof(double)*NxNyNz);
	phB=(double *)malloc(sizeof(double)*NxNyNz);
	phC=(double *)malloc(sizeof(double)*NxNyNz);
	phD=(double *)malloc(sizeof(double)*NxNyNz);
	phS=(double *)malloc(sizeof(double)*NxNyNz);
	eta=(double *)malloc(sizeof(double)*NxNyNz);
	kxyz=(double *)malloc(sizeof(double)*NxNyNz);
	//wAin=(double *)malloc(sizeof(double)*Nx*Ny*Nz);
	//wBin=(double *)malloc(sizeof(double)*Nx*Ny*Nz);
	
/************* x along the cylinder ***************/

		fp=fopen("para","r");
		fscanf(fp,"%d",&in);		//Rsp is the radius of the pore; in=1: inputing configuration is given;
		fscanf(fp,"%lf,%lf,%lf,%lf,%lf,%lf",&hAB,&hAC,&hAD,&hBC,&hBD,&hCD);
		fscanf(fp,"%lf,%lf,%lf,%lf",&hAS,&hBS,&hCS,&hDS);
		fscanf(fp,"%lf,%lf,%lf",&fA,&fB,&fC);
		fscanf(fp,"%d, %lf",&N_BCP,&c_BCP);
	    fscanf(fp,"%lf, %lf, %lf",&lx, &ly, &lz);			//lx0: length of the pore; LL: the unit of length;
	    fscanf(fp,"%s",FEname);				//output file name for parameters;
	    fscanf(fp,"%s",phname);				//output file name for configuration(pha);
		fscanf(fp,"%s",Wname);				//output file name for configuration(W);
		fscanf(fp, "%lf", &ds0);
		fscanf(fp, "%lf", &A_rand);
		fscanf(fp, "%d, %lf", &S_type, &sigm_S);
		fscanf(fp, "%lf", &f_PL);
	    fclose(fp);
                
                ly=lx;
                lz=lx;
	  	dx=lx/Nx;
		dy=ly/Ny;
		dz=lz/Nz;
		//dx=dx*(1.0+1.0/256);
		//lx=Nx*dx;


		//fB = 0.5*(1.0-fA);
		fD = 1.0-fA-fB-fC;
	    c_S=1.0-c_BCP;


	        printf("xAB=%lf,fA=%lf\n",hAB,fA);
	        printf("nx=%d,lx=%lf\n",Nx,lx);
		
        	fp=fopen(FEname,"w");
		fprintf(fp,"Nx=Ny=%d, Nz=%d\n",Ny,Nx);
        	fprintf(fp,"The surface only attract B, and do not repulse A\n");	
		fprintf(fp,"hAB=%lf, hAC=%lf, hAD=%lf, hBC=%lf, hBD=%lf, hCD=%lf\n",hAB,hAC,hAD,hBC,hBD,hCD);
		    fprintf(fp,"hAS=%lf, hBS=%lf, hCS=%lf, hDS=%lf\n",hAS,hBS,hCS,hDS);
		fprintf(fp,"fA=%lf, fB=%lf, fC=%lf, fD=%lf\n",fA,fB,fC,fD);
		    fprintf(fp,"N_BCP=%d,c_BCP=%lf,c_S=%lf\n",N_BCP,c_BCP,c_S);
		fprintf(fp,"lx=%.6lf, ly=%.6lf, lz=%.6lf\n",lx,ly,lz);	
            fprintf(fp,"dx=%.6lf, dy=%.6lf, dz=%.6lf\n",dx,dy,dz);
		fprintf(fp,"ds0=%.6lf, A_rand=%.6lf\n",ds0, A_rand);
		    fprintf(fp,"S_type=%d, sigm_S=%.6lf\n",S_type, sigm_S);
		if(in==0)fprintf(fp,"Random initial");
		    if(in==1)fprintf(fp,"read pha initial");
		if(in==2)fprintf(fp,"read W initial");
		    if(in==10)fprintf(fp,"Local initial, f_PL=%.6lf", f_PL);

		fclose(fp);

	NsA = ((int)(fA/ds0+1.0e-8));
	NsB = ((int)(fB/ds0+1.0e-8));
	NsC = ((int)(fC/ds0+1.0e-8));
	NsD = ((int)(fD/ds0+1.0e-8));
	NsS = ((int)(sigm_S/ds0+1.0e-8));
	printf("NsA = %d, NsB = %d, NsC = %d, NsD = %d, NsS = %d\n", NsA, NsB, NsC, NsD, NsS);
	

	//**************************definition of surface field and confinement***********************


	for(i=0;i<=Nx/2-1;i++)kx[i]=2*Pi*i*1.0/Nx/dx;
	for(i=Nx/2;i<Nx;i++)kx[i]=2*Pi*(i-Nx)*1.0/dx/Nx;
	for(i=0;i<Nx;i++)kx[i]*=kx[i];

	for(i=0;i<=Ny/2-1;i++)ky[i]=2*Pi*i*1.0/Ny/dy;
	for(i=Ny/2;i<Ny;i++)ky[i]=2*Pi*(i-Ny)*1.0/dy/Ny;
	for(i=0;i<Ny;i++)ky[i]*=ky[i];

    for(i=0;i<=Nz/2-1;i++)kz[i]=2*Pi*i*1.0/Nz/dz;
    for(i=Nz/2;i<Nz;i++)kz[i]=2*Pi*(i-Nz)*1.0/dz/Nz;
    for(i=0;i<Nz;i++)kz[i]*=kz[i];	

	//printf("local_x_start=%d\n",local_x_start);

	for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
	{
		ijk=(long)((k*Ny+j)*Nx+i);
		kxyz[ijk]=kx[i]+ky[j]+kz[k];
	}

	/***************Initialize wA, wB******************/
	if(in==0)initW(wA,wB,wC,wD,wS);
	else if(in==10)initW_Local(wA,wB,wC,wD,wS);
	else if(in==1)
	{
	fp=fopen("pha.dat","r");
	 	//fscanf(fp,"Nx=%d, Ny=%d, Nz=%d\n",&Nx1,&Ny1,&Nz1);
                //fscanf(fp,"dx=%lf, dy=%lf, dz=%lf\n",&dx1,&dy1,&dz1);
	for(i=0;i<Nx;i++)for(j=0;j<Ny;j++)for(k=0;k<Nz;k++)
		{
		fscanf(fp,"%lf %lf %lf %lf %lf",&e1,&e2,&e3,&e4,&e5);

			ijk=(long)((k*Ny+j)*Nx+i);
			wA[ijk]=(hAB*e2+hAC*e3+hAD*e4+hAS*e5)*(1.0+A_rand*(drand48()-0.5));
			wB[ijk]=(hAB*e1+hBC*e3+hBD*e4+hBS*e5)*(1.0+A_rand*(drand48()-0.5));
			wC[ijk]=(hBC*e2+hAC*e1+hCD*e4+hCS*e5)*(1.0+A_rand*(drand48()-0.5));
			wD[ijk]=(hAD*e1+hBD*e2+hCD*e3+hDS*e5)*(1.0+A_rand*(drand48()-0.5));
			wS[ijk]=(hAS*e1+hBS*e2+hCS*e3+hDS*e4)*(1.0+A_rand*(drand48()-0.5));

		}
		//fclose(fp);
	}
    else if(in==2)
	{
	fp=fopen("W.dat","r");
	 	fscanf(fp,"Nx=%d, Ny=%d, Nz=%d\n",&Nx1,&Ny1,&Nz1);
                fscanf(fp,"dx=%lf, dy=%lf, dz=%lf\n",&dx1,&dy1,&dz1);
	for(i=0;i<Nx;i++)for(j=0;j<Ny;j++)for(k=0;k<Nz;k++)
		{
		fscanf(fp,"%lf %lf %lf %lf %lf %lf",&e1,&e2,&e3,&e4,&e5,&e6);

			ijk=(long)((k*Ny+j)*Nx+i);
			wA[ijk]=e1;
			wB[ijk]=e2;
			wC[ijk]=e3;
			wD[ijk]=e4;
			wS[ijk]=e5;
			eta[ijk]=e6;

		}
		//fclose(fp);
	}

	e1=freeE(wA,wB,wC,wD,wS,phA,phB,phC,phD,phS,eta);

	//write_ph(phA,phB,wA,wB);

	free(wA);
	free(wB);
	free(wC);
	free(wD);
	free(wS);
	free(phA);
	free(phB);
	free(phC);
	free(phD);
	free(phS);
	free(eta);
	free(kxyz);

	return 1;
}

//********************Output configuration******************************

void write_ph(double *phA,double *phB,double *phC,double *phD,double *phS)
{
int i,j,k;
long ijk;
FILE *fp=fopen(phname,"w");

//fprintf(fp,"Nx=%d, Ny=%d, Nz=%d\n",Nx,Ny,Nz);
//fprintf(fp,"dx=%lf, dy=%lf, dz=%lf\n",dx,dy,dz);

	for(k=0;k<Nz;k++)
		{
		for(j=0;j<Ny;j++)
			{
			for(i=0;i<Nx;i++)
				{
				ijk=(long)((k*Ny+j)*Nx+i);


				fprintf(fp,"%lf %lf %lf %lf %lf\n",phA[ijk],phB[ijk],phC[ijk],phD[ijk],phS[ijk]);

				}
			//fprintf(fp,"\n");
			}
		//fprintf(fp,"\n");
		}		
	fclose(fp);

}


void write_W(double *wA,double *wB,double *wC,double *wD,double *wS,double *eta)
{
int i,j,k;
long ijk;
FILE *fp=fopen(Wname,"w");

fprintf(fp,"Nx=%d, Ny=%d, Nz=%d\n",Nx,Ny,Nz);
fprintf(fp,"dx=%lf, dy=%lf, dz=%lf\n",dx,dy,dz);

	for(k=0;k<Nz;k++)
		{
		for(j=0;j<Ny;j++)
			{
			for(i=0;i<Nx;i++)
				{
				ijk=(long)((k*Ny+j)*Nx+i);


				fprintf(fp,"%lf %lf %lf %lf %lf %lf\n",wA[ijk],wB[ijk],wC[ijk],wD[ijk],wS[ijk],eta[ijk]);

				}
			//fprintf(fp,"\n");
			}
		//fprintf(fp,"\n");
		}		
	fclose(fp);

}

void initW(double *wA,double *wB,double *wC,double *wD,double *wS)
	{
	int i,j,k;
	long ijk;
	
	for(k=0;k<Nz;k++)
		{
		for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
			{
			ijk=(long)((k*Ny+j)*Nx+i);
			wA[ijk]=((hAB*fB+hAC*fC+hAD*fD)*c_BCP+hAS*c_S)*(1.0+A_rand*(drand48()-0.5));
			wB[ijk]=((hAB*fA+hBC*fC+hBD*fD)*c_BCP+hBS*c_S)*(1.0+A_rand*(drand48()-0.5));
			wC[ijk]=((hBC*fB+hAC*fA+hCD*fD)*c_BCP+hCS*c_S)*(1.0+A_rand*(drand48()-0.5));
			wD[ijk]=((hAD*fA+hBD*fB+hCD*fC)*c_BCP+hDS*c_S)*(1.0+A_rand*(drand48()-0.5));
			wS[ijk]=((hAS*fA+hBS*fB+hCS*fC+hDS*fD)*c_BCP)*(1.0+A_rand*(drand48()-0.5));
			}
		}
	}

void initW_Local(double *wA,double *wB,double *wC,double *wD,double *wS)
	{
	int i,j,k;
	long ijk;
	double Rsq,rsqd,rx,ry,rz,rx0,ry0,rz0;

	Rsq=pow(0.75*c_BCP*lx*ly*lz/Pi/f_PL,2.0/3);
	printf("Rsq=%lf",Rsq);

	rx0=lx*0.5;
	ry0=ly*0.5;
	rz0=lz*0.5;
	
	for(k=0;k<Nz;k++)
	{
		for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
		{
			ijk=(long)((k*Ny+j)*Nx+i);

			rx=(i+0.5)*dx;
			ry=(j+0.5)*dy;
			rz=(k+0.5)*dz;
			rsqd=(rx-rx0)*(rx-rx0)+(ry-ry0)*(ry-ry0)+(rz-rz0)*(rz-rz0);
			if(rsqd<Rsq)
			{
				wA[ijk]=( (hAB*fB+hAC*fC+hAD*fD)*f_PL + hAS*(1.0-f_PL) )*(1.0+A_rand*(drand48()-0.5));
			    wB[ijk]=( (hAB*fA+hBC*fC+hBD*fD)*f_PL + hBS*(1.0-f_PL) )*(1.0+A_rand*(drand48()-0.5));
				wC[ijk]=( (hAC*fA+hBC*fB+hCD*fD)*f_PL + hCS*(1.0-f_PL) )*(1.0+A_rand*(drand48()-0.5));
				wD[ijk]=( (hAD*fA+hBD*fB+hCD*fC)*f_PL + hDS*(1.0-f_PL) )*(1.0+A_rand*(drand48()-0.5));
				wS[ijk]=( (hAS*fA+hBS*fB+hCS*fC+hDS*fD)*f_PL )*(1.0+A_rand*(drand48()-0.5));
			}
			else
			{
				wA[ijk]=hAS*(1.0+A_rand*(drand48()-0.5));
			    wB[ijk]=hBS*(1.0+A_rand*(drand48()-0.5));
				wC[ijk]=hCS*(1.0+A_rand*(drand48()-0.5));
				wD[ijk]=hDS*(1.0+A_rand*(drand48()-0.5));
				wS[ijk]=0.0;
			}
		}
	}
}

//*************************************main loop****************************************

double freeE(double *wA,double *wB,double *wC,double *wD,double *wS,double *phA,double *phB,double *phC,double *phD,double *phS,
             double *eta)
	{
	int i,j,k,iter,maxIter;
	long ijk;
	//double freeEnergy,freeOld,qC;
	double freeEnergy,freeOld,qC_BCP,qC_S;
	double freeW,freeU,freeS,freeDiff,freeWsurf;
	double freeS_BCP, freeS_S;
	double freeAB, freeAC, freeAD, freeAS, freeBC, freeBD, freeBS, freeCD, freeCS, freeDS;
	double freeUA, freeUB, freeUC, freeUD, freeUS, freeUBD;
	double freeWA, freeWB, freeWC, freeWD, freeWBCP, freeWS;
	double freeSW_BCP, freeSW_S;
	double Sm1,Sm2,wopt,wcmp,beta,psum,fpsum,*psuC;
	//double *waDiff,*wbDiff,inCompMax,wa0, wb0;
	double *waDiff,*wbDiff,*wcDiff,*wdDiff,*wsDiff,inCompMax,wa0, wb0, wc0, wd0, ws0;
	
	
	psuC=(double *)malloc(sizeof(double)*NxNyNz);
	waDiff=(double *)malloc(sizeof(double)*NxNyNz);
	wbDiff=(double *)malloc(sizeof(double)*NxNyNz);
	wcDiff=(double *)malloc(sizeof(double)*NxNyNz);
	wdDiff=(double *)malloc(sizeof(double)*NxNyNz);
	wsDiff=(double *)malloc(sizeof(double)*NxNyNz);

        Sm1=2.0e-5;
        Sm2=0.1e-10;
        maxIter=MaxIT;
        wopt=0.020;
        wcmp=0.05;
        beta=1.0;

        //dx=lx/Nx;
	//dy=dx;

        iter=0;	

	freeEnergy=0.0;
	
	do
		{
        iter=iter+1;

		wa0 = 0.0;
		wb0 = 0.0;
		wc0 = 0.0;
		wd0 = 0.0;
		ws0 = 0.0;

		for(ijk=0; ijk<NxNyNz;ijk++)
		{
			wa0 += wA[ijk];
			wb0 += wB[ijk];
			wc0 += wC[ijk];
			wd0 += wD[ijk];
			ws0 += wS[ijk];
		}

		wa0/=NxNyNz;
		wb0/=NxNyNz;
		wc0/=NxNyNz;
		wd0/=NxNyNz;
		ws0/=NxNyNz;

		for(ijk=0; ijk<NxNyNz;ijk++)
		{
			wA[ijk]-=wa0;
			wB[ijk]-=wb0;
			wC[ijk]-=wc0;
			wD[ijk]-=wd0;
			wS[ijk]-=ws0;
		}

        qC_BCP=getConc_BCP(phA,phB,phC,phD,1.0,wA,wB,wC,wD);
		if(S_type==0)qC_S=getConc_S(phS,wS);
		if(S_type==1)qC_S=getConc_Sq(phS,wS);

		freeW=0.0;
		freeWA=0.0;
		freeWB=0.0;
		freeWC=0.0;
		freeWD=0.0;
		freeWBCP=0.0;
		freeWS=0.0;

        freeAB=0.0;
		freeAC=0.0;
		freeAD=0.0;
		freeAS=0.0;
		freeBC=0.0;
		freeBD=0.0;
		freeBS=0.0;
		freeCD=0.0;
		freeCS=0.0;
		freeDS=0.0;

		freeS=0.0;
		freeWsurf=0.0;
		inCompMax=0.0;
				
           for(ijk=0; ijk<NxNyNz; ijk++)
				{

	            //eta[ijk]=(wA[ijk]+wB[ijk]-hAB)/2;

			    eta[ijk]=0.2*(  wA[ijk]+wB[ijk]+wC[ijk]+wD[ijk]+wS[ijk]-
		  ( hAB*(1.0-phC[ijk]-phD[ijk]-phS[ijk])+hAC*(1.0-phB[ijk]-phD[ijk]-phS[ijk])+hAD*(1.0-phC[ijk]-phB[ijk]-phS[ijk])+
		  hBC*(1.0-phA[ijk]-phD[ijk]-phS[ijk])+hBD*(1.0-phA[ijk]-phC[ijk]-phS[ijk])+hCD*(1.0-phA[ijk]-phB[ijk]-phS[ijk])+
		  hAS*(1.0-phB[ijk]-phC[ijk]-phD[ijk])+hBS*(1.0-phC[ijk]-phA[ijk]-phD[ijk])+hCS*(1.0-phA[ijk]-phB[ijk]-phD[ijk])+hDS*(1.0-phA[ijk]-phB[ijk]-phC[ijk]) )  );

					//psum=1.0-phA[ijk]-phB[ijk];
				    psum=1.0-phA[ijk]-phB[ijk]-phC[ijk]-phD[ijk]-phS[ijk];
					psuC[ijk]=psum;
					fpsum=fabs(psum);
					if(fpsum>inCompMax)inCompMax=fpsum;
					//waDiff[ijk]=hAB*phB[ijk]+eta[ijk]-wA[ijk];
					//wbDiff[ijk]=hAB*phA[ijk]+eta[ijk]-wB[ijk];
					waDiff[ijk]=hAB*phB[ijk]+hAC*phC[ijk]+hAD*phD[ijk]+hAS*phS[ijk]+eta[ijk]-wA[ijk];
					wbDiff[ijk]=hBC*phC[ijk]+hAB*phA[ijk]+hBD*phD[ijk]+hBS*phS[ijk]+eta[ijk]-wB[ijk];
					wcDiff[ijk]=hAC*phA[ijk]+hBC*phB[ijk]+hCD*phD[ijk]+hCS*phS[ijk]+eta[ijk]-wC[ijk];
					wdDiff[ijk]=hAD*phA[ijk]+hBD*phB[ijk]+hCD*phC[ijk]+hDS*phS[ijk]+eta[ijk]-wD[ijk];
					wsDiff[ijk]=hAS*phA[ijk]+hBS*phB[ijk]+hCS*phC[ijk]+hDS*phD[ijk]+eta[ijk]-wS[ijk];

					waDiff[ijk]-=wcmp*psum;
					wbDiff[ijk]-=wcmp*psum;
					wcDiff[ijk]-=wcmp*psum;
					wdDiff[ijk]-=wcmp*psum;
					wsDiff[ijk]-=wcmp*psum;
					
					//freeAB=freeAB+hAB*phA[ijk]*phB[ijk];
					freeAB=freeAB+hAB*phA[ijk]*phB[ijk];
					freeAC=freeAC+hAC*phC[ijk]*phA[ijk];
					freeAD=freeAD+hAD*phD[ijk]*phA[ijk];
					freeAS=freeAS+hAS*phA[ijk]*phS[ijk];
					freeBC=freeBC+hBC*phB[ijk]*phC[ijk];
					freeBD=freeBD+hBD*phB[ijk]*phD[ijk];
					freeBS=freeBS+hBS*phB[ijk]*phS[ijk];
					freeCD=freeCD+hCD*phC[ijk]*phD[ijk];
					freeCS=freeCS+hCS*phC[ijk]*phS[ijk];
					freeDS=freeDS+hDS*phD[ijk]*phS[ijk];

					//freeW=freeW-(wA[ijk]*phA[ijk]+wB[ijk]*phB[ijk]);
					freeWA = freeWA-wA[ijk]*phA[ijk];
					freeWB = freeWB-wB[ijk]*phB[ijk];
					freeWC = freeWC-wC[ijk]*phC[ijk];
					freeWD = freeWD-wD[ijk]*phD[ijk];
					freeWS = freeWS-wS[ijk]*phS[ijk];


                }											
		
		    freeWA/=NxNyNz;
			freeWB/=NxNyNz;
			freeWC/=NxNyNz;
			freeWD/=NxNyNz;
			freeWS/=NxNyNz;

			freeWBCP = freeWA+freeWB+freeWC+freeWD;
			freeW = freeWBCP+freeWS;


			freeAB/=NxNyNz;
            freeAC/=NxNyNz;
			freeAD/=NxNyNz;
			freeAS/=NxNyNz;
			freeBC/=NxNyNz;
			freeBD/=NxNyNz;
			freeBS/=NxNyNz;
			freeCD/=NxNyNz;
			freeCS/=NxNyNz;
			freeDS/=NxNyNz;

			freeUA=freeAB+freeAC+freeAD+freeAS;
			freeUB=freeAB+freeBC+freeBD+freeBS;
			freeUC=freeAC+freeBC+freeCD+freeCS;
			freeUD=freeAD+freeBD+freeCD+freeDS;
			freeUS=freeAS+freeBS+freeCS+freeDS;

			freeU=0.5*(freeUA+freeUB+freeUC+freeUD+freeUS);

			freeWsurf/=NxNyNz;
			//freeS=-log(qC);
			if(S_type==0)freeS=-c_BCP*log(qC_BCP/c_BCP)-c_S*N_BCP*log(qC_S/c_S);
			if(S_type==1)
			{
				freeS_BCP=-c_BCP*log(qC_BCP);
				freeS_S=-c_S/sigm_S*log(qC_S);
				freeS=freeS_BCP+freeS_S;
			}

			freeSW_BCP=freeS_BCP+freeWBCP;
			freeSW_S=freeS_S+freeWS;
			
			freeOld=freeEnergy;
			freeEnergy=freeU+freeW+freeS+freeWsurf;

                        //**** print out the free energy and error results ****

            if(iter%20==0||iter>=maxIter) 
			{
				FILE *fp=fopen("printout.dat","a");
                                //printf("%d\n",iter);
				//printf("%10.8e, %10.8e, %10.8e, %10.8e\n",freeEnergy,freeAB,freeW,freeS);
				fprintf(fp,"%d\n",iter);
				fprintf(fp,"%10.8e %10.8e %10.8e %10.8e %10.8e %e\n",freeEnergy,freeU,freeW,freeS,freeWsurf,inCompMax);
				fclose(fp);
			}

			if(iter%20==0||iter>=maxIter)
	        {
				FILE *fp=fopen("printout_freeU(A to S).dat","a");
                                //printf("%d\n",iter);
				//printf("%10.8e, %10.8e, %10.8e, %10.8e\n",freeEnergy,freeAB,freeW,freeS);
				fprintf(fp,"%d\n",iter);
				fprintf(fp,"%10.8e %10.8e %10.8e %10.8e %10.8e\n",freeUA,freeUB,freeUC,freeUD,freeUS);
				fclose(fp);
			}


			if(iter%20==0||iter>=maxIter)
	        {
				FILE *fp=fopen("printout_freeU(AB to DS).dat","a");
                                //printf("%d\n",iter);
				//printf("%10.8e, %10.8e, %10.8e, %10.8e\n",freeEnergy,freeAB,freeW,freeS);
				fprintf(fp,"%d\n",iter);
				fprintf(fp,"%10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e %10.8e\n",
					freeAB, freeAC, freeAD, freeAS, freeBC, freeBD, freeBS, freeCD, freeCS, freeDS);
				fclose(fp);
			}

			if(iter%20==0||iter>=maxIter)
	        {
				FILE *fp=fopen("printout_freeW(WA to WS).dat","a");
                                //printf("%d\n",iter);
				//printf("%10.8e, %10.8e, %10.8e, %10.8e\n",freeEnergy,freeAB,freeW,freeS);
				fprintf(fp,"%d\n",iter);
				fprintf(fp,"%10.8e %10.8e %10.8e %10.8e %10.8e %10.8e\n",
					freeWA, freeWB, freeWC, freeWD, freeWBCP, freeWS);
				fclose(fp);
			}


			if(iter%20==0||iter>=maxIter)
	        {
				FILE *fp=fopen("printout_freeS(BCP & Solv).dat","a");
                                //printf("%d\n",iter);
				//printf("%10.8e, %10.8e, %10.8e, %10.8e\n",freeEnergy,freeAB,freeW,freeS);
				fprintf(fp,"%d\n",iter);
				fprintf(fp,"%10.8e %10.8e\n",
					freeS_BCP, freeS_S);
				fclose(fp);
			}

			if(iter%20==0||iter>=maxIter)
	        {
				FILE *fp=fopen("printout_freeSW(BCP & Solv).dat","a");
                                //printf("%d\n",iter);
				//printf("%10.8e, %10.8e, %10.8e, %10.8e\n",freeEnergy,freeAB,freeW,freeS);
				fprintf(fp,"%d\n",iter);
				fprintf(fp,"%10.8e %10.8e\n",
					freeSW_BCP, freeSW_S);
				fclose(fp);
			}

			printf(" %5d : %.8e, %.8e\n", iter, freeEnergy, inCompMax);
			freeDiff=fabs(freeEnergy-freeOld);


		//if(freeDiff>Sm2)
		//	{
        for(ijk=0; ijk<NxNyNz; ijk++)	
		{
			wA[ijk]+=wopt*waDiff[ijk];
            wB[ijk]+=wopt*wbDiff[ijk];
			wC[ijk]+=wopt*wcDiff[ijk];
			wD[ijk]+=wopt*wdDiff[ijk];
			wS[ijk]+=wopt*wsDiff[ijk];
		}
		//	}
		if(iter%200==0)
		{
			write_ph(phA,phB,phC,phD,phS);
			write_W(wA,wB,wC,wD,wS,eta);
		}
		}while(iter<maxIter&&(inCompMax>Sm1||freeDiff>Sm2||iter<231));
	
	free(psuC);
	free(waDiff);
	free(wbDiff);
	free(wcDiff);
	free(wdDiff);
	free(wsDiff);

	return freeDiff;
	}

double getConc_BCP(phlA,phlB,phlC,phlD,phs0,wA,wB,wC,wD)
	double *phlA,*phlB,*phlC,*phlD,phs0;
	double *wA,*wB,*wC,*wD;
	{
	int i,j,k,iz;
	long ijk,ijkiz;
	double *qA,*qcA,*qB,*qcB,*qC,*qcC,*qD,*qcD;
	double ql,ffl,fflA,fflB,fflC,fflD,dzA,dzB,dzC,dzD,*qInt;
	
	qA=(double *)malloc(sizeof(double)*NxNyNz*(NsA+1));
	qcA=(double *)malloc(sizeof(double)*NxNyNz*(NsA+1));
	qB=(double *)malloc(sizeof(double)*NxNyNz*(NsB+1));
	qcB=(double *)malloc(sizeof(double)*NxNyNz*(NsB+1));
	qC=(double *)malloc(sizeof(double)*NxNyNz*(NsC+1));
	qcC=(double *)malloc(sizeof(double)*NxNyNz*(NsC+1));
	qD=(double *)malloc(sizeof(double)*NxNyNz*(NsD+1));
	qcD=(double *)malloc(sizeof(double)*NxNyNz*(NsD+1));
	qInt=(double *)malloc(sizeof(double)*NxNyNz);
	

	for(ijk=0;ijk<NxNyNz;ijk++)
		{
		qInt[ijk]=1.0;
		}

	sovDifFft(qA,wA,qInt,fA,NsA,1);	//0 to fa for qA

	sovDifFft(qcD,wD,qInt,fD,NsD,-1);	//1 to fa+fb+fc for qcD


	ZDIMM=NsA+1;
	for(ijk=0;ijk<NxNyNz;ijk++)
		{
		qInt[ijk]=qA[ijk*ZDIMM+NsA];
		}

	sovDifFft(qB,wB,qInt,fB,NsB,1);      //fa to fa+fb for qB

	ZDIMM=NsB+1;
	for(ijk=0;ijk<NxNyNz;ijk++)
		{
		qInt[ijk]=qB[ijk*ZDIMM+NsB];
		}

	sovDifFft(qC,wC,qInt,fC,NsC,1);      //fa+fb to 1 for qC

	ZDIMM=NsC+1;
	for(ijk=0;ijk<NxNyNz;ijk++)
		{
		qInt[ijk]=qC[ijk*ZDIMM+NsC];
		}

	sovDifFft(qD,wD,qInt,fD,NsD,1);      //fa+fb+fc to 1 for qD



	ZDIMM=NsD+1;
	for(ijk=0;ijk<NxNyNz;ijk++)
		{
		qInt[ijk]=qcD[ijk*ZDIMM];
		}

	sovDifFft(qcC,wC,qInt,fC,NsC,-1);	//fa+fb+fc to fa+fb for qcC

	ZDIMM=NsC+1;
	for(ijk=0;ijk<NxNyNz;ijk++)
		{
		qInt[ijk]=qcC[ijk*ZDIMM];
		}

	sovDifFft(qcB,wB,qInt,fB,NsB,-1);	//fa+fb to fa for qcB

	ZDIMM=NsB+1;
	for(ijk=0;ijk<NxNyNz;ijk++)
		{
		qInt[ijk]=qcB[ijk*ZDIMM];
		}

	sovDifFft(qcA,wA,qInt,fA,NsA,-1);    //fa to 0 for qcA



	ql=0.0;
	ZDIMM=NsD+1;
	for(ijk=0; ijk<NxNyNz; ijk++)
		{
		ql+=qD[ijk*ZDIMM+NsD];
		}
	
	ql/=NxNyNz;
	
	ffl=phs0/ql;
	dzA=fA/NsA;
	dzB=fB/NsB;
	dzC=fC/NsC;
	dzD=fD/NsD;
	fflA=dzA*ffl;
	fflB=dzB*ffl;
	fflC=dzC*ffl;
	fflD=dzD*ffl;

	for(ijk=0; ijk<NxNyNz; ijk++)
		{
		//ijk=(i*Ny+j)*Nz+k;
		phlA[ijk]=0.0;
		phlB[ijk]=0.0;
		phlC[ijk]=0.0;
		phlD[ijk]=0.0;

			ZDIMM=NsA+1;
			for(iz=0;iz<=NsA;iz++)
				{
				ijkiz=ijk*ZDIMM+iz;
				if(iz==0||iz==NsA)phlA[ijk]+=(0.50*qA[ijkiz]*qcA[ijkiz]);
				else phlA[ijk]+=(qA[ijkiz]*qcA[ijkiz]);
				}
			ZDIMM=NsB+1;
			for(iz=0;iz<=NsB;iz++)
				{
				ijkiz=ijk*ZDIMM+iz;
				if(iz==0||iz==NsB)phlB[ijk]+=(0.50*qB[ijkiz]*qcB[ijkiz]);
				else phlB[ijk]+=(qB[ijkiz]*qcB[ijkiz]);
				}
			ZDIMM=NsC+1;
			for(iz=0;iz<=NsC;iz++)
				{
				ijkiz=ijk*ZDIMM+iz;
				if(iz==0||iz==NsC)phlC[ijk]+=(0.50*qC[ijkiz]*qcC[ijkiz]);
				else phlC[ijk]+=(qC[ijkiz]*qcC[ijkiz]);
				}
			ZDIMM=NsD+1;
			for(iz=0;iz<=NsD;iz++)
				{
				ijkiz=ijk*ZDIMM+iz;
				if(iz==0||iz==NsD)phlD[ijk]+=(0.50*qD[ijkiz]*qcD[ijkiz]);
				else phlD[ijk]+=(qD[ijkiz]*qcD[ijkiz]);
				}
		/* phlA[ijk]*=fflA;
		phlB[ijk]*=fflB; */

		phlA[ijk]*=fflA*c_BCP;
		phlB[ijk]*=fflB*c_BCP;
		phlC[ijk]*=fflC*c_BCP;
		phlD[ijk]*=fflD*c_BCP;


		}
	free(qA);
	free(qB);
	free(qC);
	free(qD);
	free(qcA);
	free(qcB);
	free(qcC);
	free(qcD);
	free(qInt);

	return ql;
	}



double getConc_S(phlS,wS)
	double *phlS;
	double *wS;
	{
	long ijk;
	double ql;


	ql=0.0;
    for(ijk=0; ijk<NxNyNz; ijk++)
		{
		phlS[ijk]=exp(-wS[ijk]/N_BCP);
		ql+=phlS[ijk];
		}
	ql/=NxNyNz;


	for(ijk=0; ijk<NxNyNz; ijk++)
		{
		phlS[ijk]*=c_S/ql;
		}


	return ql;
	}


double getConc_Sq(phlS,wS)
	double *phlS;
	double *wS;
	{
	int i,j,k,iz;
	long ijk,ijkiz,ijkizc;
	double *qS,*qcS;
	double ql,ffl,fflS,dzS,*qInt;

	
	qS=(double *)malloc(sizeof(double)*NxNyNz*(NsS+1));
	qcS=(double *)malloc(sizeof(double)*NxNyNz*(NsS+1));
	qInt=(double *)malloc(sizeof(double)*NxNyNz);

	for(ijk=0;ijk<NxNyNz;ijk++)
		{
		qInt[ijk]=1.0;
		}

	sovDifFft(qS,wS,qInt,sigm_S,NsS,1);	//0 to sigm_S for qS


	ZDIMM=NsS+1;

	for(ijk=0; ijk<NxNyNz; ijk++)  // qcS
	{
		for(iz=0;iz<=NsS;iz++)
		{
			ijkiz=ijk*ZDIMM+iz;
			ijkizc=ijk*ZDIMM+(NsS-iz);
			qcS[ijkizc]=qS[ijkiz];
		}
	}


    ql=0.0;
	for(ijk=0; ijk<NxNyNz; ijk++)
		{
		ql+=qS[ijk*ZDIMM+NsS];
		}
	
	ql/=NxNyNz;
	
	ffl=1.0/ql;
	dzS=sigm_S/NsS;
	fflS=dzS*ffl;

	for(ijk=0; ijk<NxNyNz; ijk++)
		{
		phlS[ijk]=0.0;


			ZDIMM=NsS+1;
			for(iz=0;iz<=NsS;iz++)
				{
				ijkiz=ijk*ZDIMM+iz;
				if(iz==0||iz==NsS)phlS[ijk]+=(0.50*qS[ijkiz]*qcS[ijkiz]);
				else phlS[ijk]+=(qS[ijkiz]*qcS[ijkiz]);
				}

		phlS[ijk]*=fflS*c_S/sigm_S;

		}
	free(qS);
	free(qcS);
	free(qInt);

	return ql;
	}


void sovDifFft(double *g,double *w,double *qInt,
	double z,int ns,int sign)
{
    int i,j,k,iz;
    unsigned long ijk,ijkr;
    double dzc,*wdz;
    double *kxyzdz,dzc2;
	double *in;
	fftw_complex *out;
	fftw_plan p_forward, p_backward;
	
	wdz=(double *)malloc(sizeof(double)*NxNyNz);
	kxyzdz=(double *)malloc(sizeof(double)*NxNyNz);
	in=(double *)malloc(sizeof(double)*NxNyNz);

	out=(fftw_complex *)malloc(sizeof(fftw_complex)*NxNyNz1);
	dzc=z/ns;
	dzc2=0.50*dzc;
	ZDIMM=ns+1;
    for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nx;i++)
	//for(ijk=0;ijk<total_local_size;ijk++)
    {
		ijk=(k*Ny+j)*Nx+i;
        kxyzdz[ijk]=exp(-dzc*kxyz[ijk]);
        wdz[ijk]=exp(-w[ijk]*dzc2);
    }
	p_forward = fftw_plan_dft_r2c_3d(Nz, Ny, Nx, in, out, FFTW_ESTIMATE);
	p_backward = fftw_plan_dft_c2r_3d(Nz, Ny, Nx, out, in, FFTW_ESTIMATE);
	if(sign==1)
	{
		//for(i=0;i<local_nx;i++)for(j=0;j<Ny;j++)for(k=0;k<Nz;k++)
		for(ijk=0;ijk<NxNyNz;ijk++)
		{
			//ijk=(i*Ny+j)*Nz+k;
			g[ijk*ZDIMM]=qInt[ijk];
		}

		for(iz=1;iz<=ns;iz++)
		{
			//for(i=0;i<Nx;i++)for(j=0;j<Ny;j++)for(k=0;k<Nz;k++)
			for(ijk=0;ijk<NxNyNz;ijk++)
			{
				in[ijk]=g[ijk*ZDIMM+iz-1]*wdz[ijk];
			}

			fftw_execute (p_forward);

			
	for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nxh1;i++)
            {
				ijk=(k*Ny+j)*Nxh1+i;
				ijkr=(k*Ny+j)*Nx+i;
                out[ijk][0]*=kxyzdz[ijkr];		//out[].re or .im for fftw2
                out[ijk][1]*=kxyzdz[ijkr];		//out[][0] or [1] for fftw3
            }

			fftw_execute(p_backward);
			
            //for(i=0;i<Nx;i++)for(j=0;j<Ny;j++)for(k=0;k<Nz;k++)
			for(ijk=0;ijk<NxNyNz;ijk++)
            {
				//ijk=(i*Ny+j)*Nz2+k;
				//ijkr=(i*Ny+j)*Nz+k;
                g[ijk*ZDIMM+iz]=in[ijk]*wdz[ijk]/NxNyNz;
			}
		}
	}
	else 
	{

         //for(i=0;i<local_nx;i++)for(j=0;j<Ny;j++)for(k=0;k<Nz;k++)
		for(ijk=0;ijk<NxNyNz;ijk++)
        {
			//ijk=(i*Ny+j)*Nz+k;
            g[ijk*ZDIMM+ns] = qInt[ijk];
        }
		
		for(iz=ns-1;iz>=0;iz--)
		{
			for(ijk=0;ijk<NxNyNz;ijk++)
			{
				in[ijk]=g[ijk*ZDIMM+iz+1]*wdz[ijk];
			}

			fftw_execute(p_forward);
			
            for(k=0;k<Nz;k++)for(j=0;j<Ny;j++)for(i=0;i<Nxh1;i++)
            {
				ijk=(k*Ny+j)*Nxh1+i;
				ijkr=(k*Ny+j)*Nx+i;
                out[ijk][0]*=kxyzdz[ijkr];
                out[ijk][1]*=kxyzdz[ijkr];
            }

			fftw_execute(p_backward);

            //for(i=0;i<Nx;i++)for(j=0;j<Ny;j++)for(k=0;k<Nz;k++)
			for(ijk=0;ijk<NxNyNz;ijk++)
            {
				//ijk=(i*Ny+j)*Nz2+k;
				//ijkr=(i*Ny+j)*Nz+k;
                g[ijk*ZDIMM+iz]=in[ijk]*wdz[ijk]/NxNyNz;
			}	
		}
	}
	fftw_destroy_plan ( p_forward );
	fftw_destroy_plan ( p_backward );
	free(wdz);
	free(kxyzdz);
	free(in);
	free(out);
}




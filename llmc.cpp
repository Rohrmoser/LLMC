//This is work done by Martin Rohrmoser, if you use it please cite: arXiv:2607.18464 [hep-ph]
//State: 07/12/2026

#include<iostream>
#include<sstream>
#include<string>
#include <cstdlib>
#include<math.h>
#include<fstream>
using namespace std;

#define DEBUG 0
#if DEBUG == 1
#define debugcout cout
#endif
#if DEBUG == 0
#define debugcout if(false)cout
#endif

#define Nr0 600
#define Nr1 600
#define Nphi 300

namespace mrlib{
float rand01(void)
{
return static_cast<  float>(rand()%RAND_MAX)/static_cast<  float>(RAND_MAX);
}
const float pi=3.1415926;
}
using namespace mrlib;
enum modeltype{DLLA,FULLMAX,SIG1};//DLLA=0,FULLMAX=1...
struct paramset{double alphabar,rho,r0,rmax,ymax; modeltype model;};
struct diplength{float r,phi;};

struct cdfset{float cdf[Nr0][Nr1];};
//first index is for r0, second for r1

double K(double r0,double r1, double phi, paramset params)
{
    return (1.)*(params.alphabar/(2.*pi))*(r0*r0)/(r1*r1*(r0*r0+r1*r1-2.0*r0*r1*cos(phi)));
}

void calculateSigmas(cdfset &tmp,paramset params)//calculate the integral only for one quarter of the plane (then multiply by 4)
{
    double rmin=params.rho, rmax=params.rmax, dr=(rmax-rmin)/Nr1;
    double dphi=2.*pi/Nphi;
    for(int i=0; i<Nr0;i++)
    {
        double r0=rmin+((rmax-rmin)/(Nr0))*((float)i);
        double wr=0.,wphiold=0.;
        double wphi=0.;
        for(double j=0;j<Nr1;j+=.5)
        {
            double r1=rmin+dr*((double)j);
            wphiold=wphi;
            wphi=0;
            
            for(double k=0.;k<Nphi;k+=.1)
            {
                double phi=dphi*((double)k);
                double r22=(r0*r0+r1*r1-2.0*r0*r1*cos(phi));
                if(r22>rmin*rmin and r22<rmax*rmax)
                {
                    wphi+=.1*r1*dphi*(K(r0,r1,phi,params)+K(r0,r1,phi+0.1*dphi,params))/2.;
                }

            }
            wr+=.5*dr*(wphi+wphiold)*0.5;
            if(abs(j-round(j))<.5)
            {tmp.cdf[i][(int)(j)]=wr;}
        }
    }
}
double sigmafull(double r0,double r1, paramset params, cdfset* dists0)
{
    double rmin=params.rho, rmax=params.rmax;
    double dr=(rmax-rmin)/Nr1;
    
    int i=min((int)floor(Nr0*(r0-rmin)/(rmax-rmin)),(int)(Nr0-1));
    int j=min((int)floor((r1-rmin)/dr),(int)(Nr1-1));
    float rx=rmin+(i)*(rmax-rmin)/((float)Nr0);
    float ry=rmin+(i+1)*(rmax-rmin)/((float)Nr0);
    float w1=dists0->cdf[i][j]+((r0-rx)/(ry-rx))*(dists0->cdf[i+1][j]-dists0->cdf[i][j]);
    float w2=dists0->cdf[i][j+1]+((r0-rx)/(ry-rx))*(dists0->cdf[i+1][j+1]-dists0->cdf[i][j+1]);
    if(i==Nr0-1)
    {
        w1=dists0->cdf[i][j];
        w2=dists0->cdf[i][j+1];
    }
    rx=rmin+(j)*(rmax-rmin)/((float)Nr1);
    ry=rmin+(j+1)*(rmax-rmin)/((float)Nr1);
    float w=w1+(r1-rx)*(w2-w1)/(ry-rx);
    if(j==Nr1-1)
    {
        w=w1;
    }
    return max(0.0f,(float) w);
}

double sigmadlla(double r0,double r1, paramset params, cdfset* dists0)
{
    return max(0.0,2.0*params.alphabar*log(r1/params.rho));
}

double sigma1(double r0,double r1, paramset params, cdfset* dists0)
{
    double w=0;
    if(r0>params.rho*1.*sqrt(2.))
    {
        w=1.0*params.alphabar*log((r0*r0-params.rho*params.rho)/(params.rho*params.rho));
    }
    return max(0.,w);

}

double sigma(double r0,double r1, paramset params, cdfset* dists0)
{
    typedef double (*fkts)(double,double,paramset,cdfset*);
    fkts w[3];
    w[DLLA]=sigmadlla;
    w[FULLMAX]=sigmafull;
    w[SIG1]=sigma1;
    return w[params.model](r0,r1,params,dists0);
}

template<const int n> class
casc
{
    public:
    diplength P[(n*(n+1))/2];
    double y[n+1];
    int nmax;
    cdfset *cdfs;
    paramset params;
    casc(paramset paramstmp, cdfset *cdfstmp)//should be the same all the time
    {
        params=paramstmp;
        nmax=1;
        cdfs=cdfstmp;
        y[0]=0.;
        P[0].r=params.r0;
        P[0].phi=0.;
        
    };
    template<const int i> void setPn(double p[i])
    {
        int j=((i-1)*i)/2;
        for(int k=0;k<i;k++)
        {
            P[j+k]=p[k];
        }
    };

    diplength getPni(int nn,int i)
    {
        int j = ((nn-1)*nn)/2;
        return P[j+i];
    }


    virtual double getlocmaxr(int nn, int i)=0;
    double getExp(int nn)
    {
        
        double w=0;
        for(int i=0; i<nn;i++)
        {
                w+=sigma(getPni(nn,i).r,getlocmaxr(nn,i),params,cdfs);
 
        }
        return w;
    }

    void select_y(int nn)
    {
        double R=rand01();
        double sigexp=getExp(nn);
        y[nn]= y[nn-1]-log(R)/sigexp;
        if(sigexp<=0)
        {y[nn]=pow(10,5);}
    }

    int select_int(int nn)//returns number of reacting dipole//should be the same all the time
    {
        int ireact=0;
        double sigexp=getExp(nn);
        double R=sigexp*rand01();
        double sign=0;
        int i=0;
        while(i<nn )
        {
            sign+=sigma(getPni(nn,i).r,getlocmaxr(nn,i),params,cdfs);
            if(sign>R)
            {
                ireact=i;
                break;
            }
            i++;
        }
        return ireact;
    }

    virtual double select_r(int nn, int i)=0;
    virtual double select_phi(double rold,double r)=0;

    virtual void kinematicTransform(double &r1,double &r2,double &phi1,double &phi2,double rold,double phiold,double rtmp,double phtmp)=0;

    void incrementPn(int nn)
    {
        select_y(nn);
        int isplit=select_int(nn);
        double rtmp=select_r(nn,isplit);
        double phtmp=select_phi(getPni(nn,isplit).r,rtmp);
        double r1,r2,phi1,phi2,rold=getPni(nn,isplit).r,phiold=getPni(nn,isplit).phi;
        kinematicTransform(r1,r2,phi1,phi2,rold,phiold,rtmp,phtmp);//needs to be implemented; depends on model: full, or dlla
        diplength p1,p2;
        p1.r=r1;
        p1.phi=phi1;
        p2.r=r2;
        p2.phi=phi2;        
        int j=((nn+1)*nn)/2;
        for(int i=0;i<nn;i++)
        {
            if(i!=isplit)
            {
                P[j+i]=getPni(nn,i);
            }
            else
            {
                P[j+i]=p1;
            }
        }
        P[j+nn]=p2;
    }

    void evolve()//should be the same all the time
    {
        do
        {
            incrementPn(nmax);
            nmax++;

        }while(nmax<n and y[nmax-1]<=params.ymax);
        if(y[nmax-1]<params.ymax){cout<<"number of dipoles n="<<n<<" too small\n";}
    }
    string print()//should be the same all the time
    {
        stringstream ss;
        
        int ishift=1, ishiftinc=1;
        for (int nn=1;nn<=n;nn++)
        {
            ss<<nn<<"|";
            for(int j=0;j<nn;j++)
            {
                ss<<getPni(nn,j)<<" ";
            }
            ss<<"\n";
        }
        return ss.str();
    }
    virtual ~casc()=0;
};
template<const int n> casc<n>::~casc(){};

///////////////////////////////////////////////////////////////////////////
template<const int n> class
cascFULLMAX: public  casc<n>
{
    public:
    cascFULLMAX(paramset paramstmp, cdfset *cdfstmp):casc<n>(paramstmp, cdfstmp){};
    double getlocmaxr(int nn, int i)
    {
        return this->params.rmax;
    }

    double select_r(int nn, int i)
    {
        double rw=0;
        double sign=sigma(this->getPni(nn,i).r,getlocmaxr(nn,i),this->params,this->cdfs);
        double R=sign*rand01();
        double dr=(getlocmaxr(nn,i)-this->params.rho)/((double)Nr1);
        for(double r=this->params.rho; r<getlocmaxr(nn,i);r+=dr/1.)
        {
            double sigtest=sigma(this->getPni(nn,i).r,r,this->params,this->cdfs);
            if(sigtest>R)
            {
                rw=r;
                break;
            }
        }
        return rw;
    }

    double select_phi(double rold,double r)
    {
        double dphi=2.*pi/((double)Nphi);
        double sign=0.;
            double rmin=this->params.rho;
            double rmax=this->params.rmax,dr=(rmax-rmin)/((double)Nr1);
        double r0=rold,r1=r;
        for(double k=0.;k<=Nphi;k+=.1)
        {
            double phi=dphi*k;
            double r22=(r0*r0+r1*r1-2.0*r0*r1*cos(phi));

            if(r22>=rmin*rmin and r22<=rmax*rmax and r>=rmin and r<=rmax and rold>=rmin and rold <=rmax)
            {
                sign+=.1*dphi*r1*(K(r0,r1, phi,this->params)+K(r0,r1, phi+0.1*dphi,this->params))/2.;
            }
        }
 
        double R=sign*rand01();
        double phsel=0;
        
        double sigphi=0.;
        for(double phi=0.;phi<2.*pi;phi+=0.1*dphi)
        {
            double r22=(rold*rold+r*r-2.0*rold*r*cos(phi));
            double rmin=this->params.rho;
            double rmax=this->params.rmax;
            if(r22>=rmin*rmin and r22<=rmax*rmax and r>=rmin and r<=rmax and rold>=rmin and rold <=rmax)
            {
                sigphi+=.1*dphi*r*(K(rold,r, phi,this->params)+K(rold,r, phi+0.1*dphi,this->params))/2.;
            }
            if(sigphi>R)
            {
                phsel=phi;
                break;
            }
        }
        return phsel;
    }

    void kinematicTransform(double &r1,double &r2,double &phi1,double &phi2,double rold,double phiold,double rtmp,double phtmp)
    {
        double xold=rold*cos(phiold),yold=rold*sin(phiold);
        phi1=phiold+phtmp;
        r1=rtmp;
        double x1=r1*cos(phi1),y1=r1*sin(phi1);
        double x2=xold-x1,y2=yold-y1;
        r2=sqrt(x2*x2+y2*y2);
        phi2=atan2(y2,x2);
    }

     ~cascFULLMAX(){};
};

///////////////////////////////////////////////////////////////////////////////////////
template<const int n> class
cascDLLA:public casc<n>
{
    public:
    cascDLLA(paramset paramstmp, cdfset *cdfstmp):casc<n>( paramstmp, cdfstmp){};

    double getlocmaxr(int nn, int i)
    {
        return this->getPni(nn,i).r;
    }

    double select_r(int nn, int i)
    {
        double sign=sigma(this->getPni(nn,i).r,getlocmaxr(nn,i),this->params,this->cdfs);
        double R=sign*rand01();
        return (this->params.rho)*exp(R/(2.*(this->params.alphabar)));
    }

    double select_phi(double rold,double r)
    {
        return 0.0;
    }

    void kinematicTransform(double &r1,double &r2,double &phi1,double &phi2,double rold,double phiold,double rtmp,double phtmp)
    {
        r1=rold;
        r2=rtmp;
        phi1=0.;
        phi2=0.;
    }

     ~cascDLLA(){}
};

template<const int n> class
cascSig1: public casc<n>
{
    public:
    cascSig1(paramset paramstmp, cdfset *cdfstmp):casc<n>( paramstmp, cdfstmp){};

    double getlocmaxr(int nn, int i)
    {
        return sqrt(pow(this->getPni(nn,i).r,2.)-pow(this->params.rho,2.));
    }
 

    double select_r(int nn, int i)
    {
        double rw=2.*pow(this->params.rho,2.);
        double Rproc=rand01(); 
        double rmin=this->params.rho;
        double r0=this->getPni(nn,i).r;
        double R1=rand01();
        if(Rproc>0.5)
        {
            
            rw=r0*r0-(r0*r0-rmin*rmin)*pow((r0*r0-rmin*rmin)/(rmin*rmin),-R1);
        }
        else
        {
            rw=(rmin*rmin)*pow((r0*r0-rmin*rmin)/(rmin*rmin),R1);
        }
        rw=sqrt(rw);
        return min(getlocmaxr(nn,i),rw);
    }

    double select_phi(double rold,double r)
    {
        double R=pi*rand01()/2.;
        double phsel=atan((rold-r)*tan(R)/(rold+r))*2.;

	if(rand01()>0.5)
	{phsel=2.*pi-phsel;}
        return 1.*phsel;
    }

    void kinematicTransform(double &r1,double &r2,double &phi1,double &phi2,double rold,double phiold,double rtmp,double phtmp)
    {
        double xold=rold*cos(phiold),yold=rold*sin(phiold);
        phi1=phiold+phtmp;
        r1=rtmp;
        double x1=r1*cos(phi1),y1=r1*sin(phi1);
        double x2=xold-x1,y2=yold-y1;
        r2=sqrt(x2*x2+y2*y2);
        phi2=atan2(y2,x2);
    }
    virtual ~cascSig1(){}
};

template<const int n> 
void fillTheGridY(double (&grid)[20][1000],casc<n>*ev,double yentries[20])
{
    int nmax=ev->nmax;
    for(int i =0; i<20;i++)
    {
        double yentry=yentries[i];
        double y=0.;
        int nn=1;
        while(y<yentry)
        {
            y=ev->y[nn];
            nn++;
        }
        if(nn<1000){grid[i][nn-1]+=1.;}
    }
}

void renormalizeTheGridY(double (&grid)[20][1000],double norm)
{
    for(int i=0; i<20;i++)
    {
        for(int j=0;j<1000;j++)
        {
            grid[i][j]=grid[i][j]*norm;
        }
    }
}

string printTheGridY(double (grid)[20][1000],double ylist[20])
    {
        stringstream ss;
        for(int i=1; i<1000;i++)
        {
            for(int j=0;j<20;j++)
            {
                ss<<i<<","<<ylist[j]<<","<<grid[j][i]<<"\n";
            }
        }
        return ss.str();
    }


paramset readParams(string filename)//format tabelaryczne: nazwa wartosc
{
    paramset ptmp;
    ifstream f;
    f.open(filename.c_str());
   for(int i=0;i<6;i++)
    {
        string varname;
        double varvaltmp;
        f>>varname>>varvaltmp;
        if(varname=="alphabar"){ptmp.alphabar=varvaltmp;}
        if(varname=="rho"){ptmp.rho=varvaltmp;}
        if(varname=="r0"){ptmp.r0=varvaltmp;}
        if(varname=="rmax"){ptmp.rmax=varvaltmp;}
        if(varname=="ymax"){ptmp.ymax=varvaltmp;}
        if(varname=="model"){ptmp.model=(modeltype)varvaltmp;}
    }
    f.close();
    return ptmp;
}

void printParams(paramset ptmp)
{
    cout<<"alphabar="<<ptmp.alphabar<<"\n";
    cout<<"rho="<<ptmp.rho<<"\n";
    cout<<"r0="<<ptmp.r0<<"\n";
    cout<<"rmax="<<ptmp.rmax<<"\n";
    cout<<"ymax="<<ptmp.ymax<<"\n";
    cout<<"model="<<ptmp.model<<"\n";
}
int main(int argc, char** argv)
{
    
    srand (time(NULL));
    string filename(argv[1]);
    paramset params=readParams(filename);
    printParams(params);

    cdfset cdfs;

    calculateSigmas(cdfs,params);

    for(int j=0;j<Nr1;j++)
    {
        debugcout<<Nr0-1<<" "<<j<<" "<<cdfs.cdf[Nr0-1][j]<<endl;
    }
    double r0tmp=0.2;
    for(double r1=params.rho;r1<0.85;r1+=0.01)
    {
    debugcout<<r1<<" "<<sigma(r0tmp,r1,params,&cdfs)<<endl;

    }

    
    int nmaxmax=0;
    double nev=10000;
    double navg=0;
        double grid[20][1000];
    double yentries[20];
    float dx=params.ymax/20.;
    float x=dx;
    for(int i=0;i<20;i++)
    {
        yentries[i]=x;
        x+=dx;
    }

    for (int i=0;i<nev;i++)
    {
    cascFULLMAX<1000> ptest(params,&cdfs);
    ptest.evolve();

    
    fillTheGridY<1000>(grid,&ptest,yentries);
    if(ptest.nmax>nmaxmax)
    {nmaxmax=ptest.nmax;}
    navg+=ptest.nmax;
    }
    renormalizeTheGridY(grid,1./nev);

    navg/=nev;
    cout<<nmaxmax<<endl;
    cout<<navg<<endl;
    ofstream o;
    o.open(argv[2]);
    o<<"N,y,Pn\n";
    o<<printTheGridY(grid,yentries);
    o.close();

    return 0;
}
//This is work done by Martin Rohrmoser, if you use it please cite: arXiv:2607.18464 [hep-ph]

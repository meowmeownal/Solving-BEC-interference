#include <cstdlib>
#define _USE_MATH_DEFINES
#include <cmath>
#include <fstream>
#include<iostream>
#include<vector>
#include<string>
#include <sstream>
#include <complex>
#include <ctime>

const int h_bar {1};  
const double Eh {27211.6};
const double atm {0.0529};

const int Nx {61};
const int Ny  {61};
const int Nz  {61};
const int Np {10000}; //particles num
const double dxyz = 300 / atm; //100 nm -> j. atm
const double a = 3.2 / atm; //scattering length nm->j. atm



const double xm = 22.99/0.000548; // Na23 mass
const double g = 4*M_PI*a/xm;

const double w_xy {60*4.1356e-12/Eh};
const double w_z {120*4.1356e-12/Eh};


void save_density_matrix(
    const std::vector<std::vector<std::complex<double>>>& slice,
    const std::string& filename)
{
    std::ofstream file(filename);
    for (const auto& row : slice)
    {
        for (const auto& v : row)
            file << std::norm(v) << " ";
        file << "\n";
    }

    file.close();
}

// units calculations ------
double nm_to_au(double x)
{
    return x / 0.0529;
}

double au_to_nm (double x)
{
    return x * 0.0529;
}
double au_to_ev (double x)
{
    return x * 27.211;
}

double ev_to_au (double x)
{
    return x / 27.211;
}
//-------------------------

const double b =5.0*xm*std::pow(w_xy,2);
const double b2 =6.0*xm*std::pow(w_xy,2);
const double aa = xm*std::pow(w_xy,2) /4.0 /std::pow(nm_to_au(1500),2);

double V_barrier(double x, double y, double z, double height)
{
    double x0 = nm_to_au(9150);
    double w  = nm_to_au(300);   // width of a barrier

    if (std::abs(x - x0) < w/2)
        return ev_to_au(height); 
    else
        return 0.0;
}



void norm(std::vector< std::vector< std::vector< std::complex<double> > > > &psi, double dx, double dy, double dz, int np) 
{
    double norm {0.0};
    for (int iz = 1; iz < Nz-1 ; ++iz)
        for (int iy = 1; iy < Ny-1 ; ++iy)
            for(int ix = 1; ix < Nx -1; ++ix)
                norm += std::norm(psi[iz][iy][ix]);

    norm = norm * dx* dy*dz;

    norm = std::sqrt(norm);
    for (int iz = 1; iz < Nz-1 ; ++iz)
        for (int iy = 1; iy < Ny-1 ; ++iy)
            for(int ix = 1; ix < Nx-1; ++ix)
                psi[iz][iy][ix] /= norm; 
}

void ground_state(double dx, std::vector< std::vector< std::vector< std::complex<double> > > > &psi,std::vector< std::vector< std::vector< std::complex<double> > > > &psi2, double &E, int np, int option)
{
//-------initializing H*psi and psi_new for calculating B-E-------
    std::vector<std::vector<std::vector<std::complex<double>>>> Hpsi(
    Nz,
    std::vector<std::vector<std::complex<double>>>(
        Ny,
        std::vector<std::complex<double>>(Nx, std::complex<double>(0.0, 0.0))));

    std::vector<std::vector<std::vector<std::complex<double>>>> Hpsi_2(
    Nz,
    std::vector<std::vector<std::complex<double>>>(
        Ny,
        std::vector<std::complex<double>>(Nx, std::complex<double>(0.0, 0.0))));



    std::vector<std::vector<std::vector<std::complex<double>>>> psi_new(
    Nz,
    std::vector<std::vector<std::complex<double>>>(
        Ny,
        std::vector<std::complex<double>>(Nx, std::complex<double>(0.0, 0.0))));

    std::vector<std::vector<std::vector<std::complex<double>>>> psi_new2(
    Nz,
    std::vector<std::vector<std::complex<double>>>(
        Ny,
        std::vector<std::complex<double>>(Nx, std::complex<double>(0.0, 0.0))));
//-----------------------------------------------------------------
    double dt = 1.25e10; 
    for(int iz = 1; iz < Nz - 1; iz++)
    {
        for(int iy = 1; iy < Ny - 1; iy++)
        {
            for(int ix = 1; ix < Nx - 1; ix++)
            {

                if(option == 0) //1 condensate
                {
                    double x = ((ix - Nx/2)+1)* dx;
                    double y = ((iy - Ny/2)+1) * dx;
                    double z = ((iz-Nz/2)+1) * dx;


                    Hpsi[iz][iy][ix] = - 0.5/xm* (psi[iz + 1][iy][ix] + psi[iz - 1][iy][ix] 
                                        + psi[iz][iy + 1][ix] + psi[iz][iy - 1][ix]
                                        + psi[iz][iy][ix + 1] + psi[iz][iy][ix - 1] - 6.0 * psi[iz][iy][ix]) / (dx*dx)  

                                        + 0.5 * xm * (w_xy*w_xy*(x*x + y*y) + w_z*w_z* z*z) *psi[iz][iy][ix]
                                        +Np* g * std::norm(psi[iz][iy][ix]) * psi[iz][iy][ix]; 
                }
                else //2 separate condesates
                {

                    double x = ((ix - Nx/2)+1)* dx;
                    double y = ((iy - Ny/2)+1) * dx;
                    double z = ((iz-Nz/2)+1) * dx;

                    double x2 = ((ix - Nx/4)+1)* dx;
                    double y2 = ((iy - Ny/2)+1) * dx;
                    double z2 = ((iz-Nz/2)+1) * dx;

                    double x3 = ((ix - 3*Nx/4)+1)* dx;
                    double y3 = ((iy - Ny/2)+1) * dx;
                    double z3 = ((iz - Nz/2)+1) * dx;


                        Hpsi[iz][iy][ix] = - 0.5/xm* (psi[iz + 1][iy][ix] + psi[iz - 1][iy][ix] 
                                            + psi[iz][iy + 1][ix] + psi[iz][iy - 1][ix]
                                            + psi[iz][iy][ix + 1] + psi[iz][iy][ix - 1] - 6.0 * psi[iz][iy][ix]) / (dx*dx)  
                                            //POTENTIAL PRABOL + barrier:
                                            +(((-b2)*x*x +aa *x*x*x*x)  + 0.5*xm*y2*y2*w_xy*w_xy + 0.5*xm*z2*z2*w_z*w_z)* psi[iz][iy][ix]
                                            //+ 0.5 * xm * (w_xy*w_xy*(x*x + y*y) + w_z*w_z* z*z + V_barrier(x,y,z,0.5)) *psi[iz][iy][ix]
                                            +Np* g * std::norm(psi[iz][iy][ix]) * psi[iz][iy][ix];

                        Hpsi_2[iz][iy][ix] = - 0.5/xm* (psi2[iz + 1][iy][ix] + psi2[iz - 1][iy][ix] 
                                            + psi2[iz][iy + 1][ix] + psi2[iz][iy - 1][ix]
                                            + psi2[iz][iy][ix + 1] + psi2[iz][iy][ix - 1] - 6.0 * psi2[iz][iy][ix]) / (dx*dx)  
                                            //POTENTIAL PRABOL + barrier:
                                            //+ 0.5 * xm * (w_xy*w_xy*(x*x + y*y) + w_z*w_z* z*z + V_barrier(x,y,z,0.5)) *psi[iz][iy][ix]
                                            + (((-b2)*x*x +aa *x*x*x*x) + 0.5*xm*y3*y3*w_xy*w_xy + 0.5*xm*z3*z3*w_z*w_z)* psi2[iz][iy][ix]
                                            +Np* g * std::norm(psi2[iz][iy][ix]) * psi2[iz][iy][ix]; //g - interaction between particles 

                    
                }

                if(option == 0)
                    psi_new[iz][iy][ix] = psi[iz][iy][ix] - dt* Hpsi[iz][iy][ix];
                else 
                {
                    psi_new[iz][iy][ix] = psi[iz][iy][ix] - dt* Hpsi[iz][iy][ix];
                    psi_new2[iz][iy][ix] = psi2[iz][iy][ix] - dt* Hpsi_2[iz][iy][ix];
                }
                    
            }
        }
    }
    psi = psi_new;
    if(option != 0)
    {
        psi2 = psi_new2;
        norm(psi2, dx, dx, dx, np);
    }

    norm(psi, dx, dx, dx, np);
    E=0.0;
    for(int iz = 1; iz < Nz - 1; iz++)
    {
        for(int iy = 1; iy < Ny - 1; iy++)
        {
            for(int ix = 1; ix < Nx - 1; ix++)
            {
                E += std::real( std::conj(psi[iz][iy][ix]) * (Hpsi[iz][iy][ix] -  g/2 * std::norm(psi[iz][iy][ix]) * psi[iz][iy][ix]) ) * dx*dx*dx; //minus half of the g interaction 

            }
        }
    }


}


void clark_nicolson(double dx, std::vector< std::vector< std::vector< std::complex<double> > > > &psi, int np, int option )
{
    double dt = 1.0*1e10; 
    const std::complex<double> I(0.0, 1.0);

    //------------------psi functions----------------------------
    std::vector<std::vector<std::vector<std::complex<double>>>> psi_old(
    Nz,
    std::vector<std::vector<std::complex<double>>>(
        Ny,
        std::vector<std::complex<double>>(Nx, std::complex<double>(0.0, 0.0))));

    std::vector<std::vector<std::vector<std::complex<double>>>> psi_k(
    Nz,
    std::vector<std::vector<std::complex<double>>>(
        Ny,
        std::vector<std::complex<double>>(Nx, std::complex<double>(0.0, 0.0))));

    std::vector<std::vector<std::vector<std::complex<double>>>> psi_new(
    Nz,
    std::vector<std::vector<std::complex<double>>>(
        Ny,
        std::vector<std::complex<double>>(Nx, std::complex<double>(0.0, 0.0))));

    //-------------hamiltonians*psi-------------------------------------
    std::vector<std::vector<std::vector<std::complex<double>>>> Hpsi_k(
    Nz,
    std::vector<std::vector<std::complex<double>>>(
        Ny,
        std::vector<std::complex<double>>(Nx, std::complex<double>(0.0, 0.0))));

    std::vector<std::vector<std::vector<std::complex<double>>>> Hpsi_old(
    Nz,
    std::vector<std::vector<std::complex<double>>>(
        Ny,
        std::vector<std::complex<double>>(Nx, std::complex<double>(0.0, 0.0))));



    psi_old = psi;
    psi_k = psi_old;
    
    for(int k = 0; k <3; ++k)
    {
        for(int iz = 1; iz < Nz - 1; iz++)  
        {
            for(int iy = 1; iy < Ny - 1; iy++)
            {
                for(int ix = 1; ix < Nx - 1; ix++)
                {

                    double y = ((iy - Ny/2)+1) * dx;
                    double z = ((iz-Nz/2)+1) * dx;
                    double x = 0;

                    if(option==0)
                    {
                        x = ((ix - Nx/2)+1)* dx;
                    }
                    if (option==1)
                    {
                        x = ((ix - Nx/4)+1)* dx;

                    }
                    if(option==2)
                    {
                        x = ((ix - 3*Nx/4)+1)* dx;

                    }

                    

                    Hpsi_old[iz][iy][ix]  = - 0.5/xm* (psi_old[iz + 1][iy][ix] + psi_old[iz - 1][iy][ix] 
                                        + psi_old[iz][iy + 1][ix] + psi_old[iz][iy - 1][ix]
                                        + psi_old[iz][iy][ix + 1] + psi_old[iz][iy][ix - 1] - 6.0 * psi_old[iz][iy][ix]) / (dx*dx)
                                        + 0.5 * xm * (w_xy*w_xy*(x*x + y*y) + w_z*w_z*z*z) * psi_old[iz][iy][ix];
                                        //+ np*g * std::norm(psi_old[iz][iy][ix]) * psi_old[iz][iy][ix];

                    Hpsi_k[iz][iy][ix]  = - 0.5/xm* (psi_k[iz + 1][iy][ix] + psi_k[iz - 1][iy][ix] 
                                        + psi_k[iz][iy + 1][ix] + psi_k[iz][iy - 1][ix]
                                        + psi_k[iz][iy][ix + 1] + psi_k[iz][iy][ix - 1] - 6.0 * psi_k[iz][iy][ix]) / (dx*dx)  
                                        + 0.5 * xm * (w_xy*w_xy*(x*x + y*y) + w_z*w_z* z*z) * psi_k[iz][iy][ix];
                                        //+np*g * std::norm(psi_k[iz][iy][ix]) * psi_k[iz][iy][ix];


                    psi_new[iz][iy][ix] = psi_old[iz][iy][ix] + -I*dt/2.0*(Hpsi_old[iz][iy][ix] + Hpsi_k[iz][iy][ix]);
                    
                }
            }
        }


        for(int iz = 1; iz < Nz - 1; iz++)
        {
            for(int iy = 1; iy < Ny - 1; iy++)
            {
                for(int ix = 1; ix < Nx - 1; ix++)
                {

                    Hpsi_old[iz][iy][ix]  = np*g * std::norm(psi_old[iz][iy][ix]) * psi_old[iz][iy][ix];

                    Hpsi_k[iz][iy][ix]  =  np*g * std::norm(psi_k[iz][iy][ix]) * psi_k[iz][iy][ix];


                    psi_new[iz][iy][ix] = psi_new[iz][iy][ix] + -I*dt/2.0*(Hpsi_old[iz][iy][ix] + Hpsi_k[iz][iy][ix]);
                    
                }
            }
        }

        psi_k=psi_new;
    }

    psi = psi_k;


}



int main()
{
    std::cout<< "haloo"<<"\n";

//initializing psi and V with 0s-------------------------------------------------
    std::vector<std::vector<std::vector<std::complex<double>>>> psi0(
    Nz,
    std::vector<std::vector<std::complex<double>>>(
        Ny,
        std::vector<std::complex<double>>(Nx, std::complex<double>(0.0, 0.0))));

    std::vector<std::vector<std::vector<std::complex<double>>>> psi0_2(
    Nz,
    std::vector<std::vector<std::complex<double>>>(
        Ny,
        std::vector<std::complex<double>>(Nx, std::complex<double>(0.0, 0.0))));

    std::vector<std::vector<std::vector<std::complex<double>>>> psi0_3(
    Nz,
    std::vector<std::vector<std::complex<double>>>(
        Ny,
        std::vector<std::complex<double>>(Nx, std::complex<double>(0.0, 0.0))));

    
    std::vector<std::vector<std::vector<std::complex<double>>>> psi0_separate(
    Nz,
    std::vector<std::vector<std::complex<double>>>(
        Ny,
        std::vector<std::complex<double>>(Nx, std::complex<double>(0.0, 0.0))));


    std::vector<std::vector<std::vector<std::complex<double>>>> psi_realtime(
    Nz,
    std::vector<std::vector<std::complex<double>>>(
        Ny,
        std::vector<std::complex<double>>(Nx, std::complex<double>(0.0, 0.0))));

//--------------------------------------------------------------------------------

std::ofstream file_gauss("gauss_psi.dat");
double sigma = Nx*dxyz/10;
double sigma2 = Nx*dxyz/9;
//generating initial psi shape with gaussian, not touching edges:
    for(int ix = 1; ix < Nx-1; ix++)
    {
        for(int iy = 1; iy < Ny-1; iy++)
        {
            for(int iz = 1; iz < Nz-1;iz++)
            {
                double x = ((ix - Nx/2)+1)* dxyz;
                double y = ((iy - Ny/2)+1) * dxyz;
                double z = ((iz-Nz/2)+1) * dxyz;

                double x2 =  ((ix - Nx/4)+1)* dxyz;
                double y2 = ((iy - Ny/2)+1) * dxyz;
                double z2 = ((iz-Nz/2)+1) * dxyz;

                double x3 = ((ix - 3*Nx/4)+1)* dxyz;
                double y3 = ((iy - Ny/2)+1) * dxyz;
                double z3 = ((iz - Nz/2)+1) * dxyz;


                psi0[iz][iy][ix] =  std::exp(- 0.5*( ( (x - nm_to_au( 0))  *(x - nm_to_au(0)) + (y-nm_to_au(0)) *(y-nm_to_au(0))  + (z-nm_to_au(0))*(z-nm_to_au(0)) ) ) / (  sigma*sigma)); 
                psi0_2[iz][iy][ix] =  std::exp(- 0.5*( ( (x2 - nm_to_au( 0))  *(x2 - nm_to_au(0)) + (y2-nm_to_au(0)) *(y2-nm_to_au(0))  + (z2-nm_to_au(0))*(z2-nm_to_au(0)) ) ) / (  sigma*sigma));
                psi0_3[iz][iy][ix] = + std::exp(- 0.5*( ( (x3 - nm_to_au( 0))  *(x3 - nm_to_au(0)) + (y3-nm_to_au(0)) *(y3-nm_to_au(0))  + (z3-nm_to_au(0))*(z3-nm_to_au(0)) ) ) / (  sigma*sigma));
            }
            
        }
    }
    norm(psi0, dxyz, dxyz, dxyz, Np);
    norm(psi0_2, dxyz, dxyz, dxyz, Np);
    norm(psi0_3, dxyz, dxyz, dxyz, Np);

    save_density_matrix(psi0[Nz/2], "gauss_psi.dat");

    file_gauss.close();


    std::vector<double> E;
    double energy {0.0};
    double energy2 {0.0};
    int x {0};



    //--------- wave function without any barrier 
    std::ofstream file_e_gs("energy.csv");
    for(int k = 0; k < 5000; k++)
    {
        ground_state(dxyz, psi0, psi0, energy, Np, 0); 
        x++;
        if(k % 100 == 0)
        {
        E.push_back(energy);
        file_e_gs<<energy * 27.211 <<", "<<x<<"\n";
        }
        if( E.size() > 1 && std::abs((E.back() - E[E.size()-2]) / E.back()) < 1e-30 )
            break; 

        std::cout<<"ground state done in: "<<double(k)/5000.0*100<<"precents"<<"\n";
    }

    save_density_matrix(psi0[Nz/2], "psi0_nobarrier.dat");


    psi_realtime = psi0;
    int time = 5001;
    int y{0};
    for(int t = 0; t < time; t++)
    {
        clark_nicolson(dxyz, psi_realtime, Np,0);
        y++;


        if(t%500 ==0)
        {
            norm(psi_realtime, dxyz, dxyz, dxyz, Np); //one condesate
            save_density_matrix(psi_realtime[Nz/2], "psi_cn_xy_t_" + std::to_string(t) + ".dat");
            
        }


        std::cout<<"real time evolutio with c-n done in: "<<double(t)/double(time)*100.0<<"precents"<<"\n";
            
    }


}                                                                                        

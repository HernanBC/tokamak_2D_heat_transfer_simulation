#include "material_properties.h"

#include <cmath>

double conductivity(int id, double T){

        if (id == 1){
            return 1;
        }
        else if (id == 2){
            //conductividad del Cu

            //la funcion se usa con K
            double T_K;
            T_K =  T + 273.15;
            return 421 - 0.0685*T_K;

        }
        else if (id == 3 || id == 4) {
            //conductividad del CuCrZr se usan dos ids porque en el mesh se definen dos con el mismo material como meshes separados

            //tambien sirve solo con K
            double T_K;
            T_K = T + 273.15;
            return 387 - 0.128*T_K;
        }
        else if (id == 5) {
            //conductividad para el Tungsteno

            double T_K;
            T_K = T + 273.15;
            
            return 241 - 0.290*T_K + 2.54e-4*std::pow(T_K, 2) - 1.03e-7*std::pow(T_K, 3) + 1.52e-11*std::pow(T_K, 4); 

        }
        else if (id == 6){

            //Tabla e interpolacion de valores para el Acero 316L(N)-IG 
         
            constexpr double eps = 1e-9;

            if (std::fabs(T - 20.0) < eps) {
                return 13.94;
            } else if (std::fabs(T - 50.0) < eps) {
                return 14.37;
            } else if (std::fabs(T - 100.0) < eps) {
                return 15.08;
            } else if (std::fabs(T - 150.0) < eps) {
                return 15.80;
            } else if (std::fabs(T - 200.0) < eps) {
                return 16.52;
            } else if (std::fabs(T - 250.0) < eps) {
                return 17.24;
            } else if (std::fabs(T - 300.0) < eps) {
                return 17.95;
            } else if (std::fabs(T - 350.0) < eps) {
                return 18.67;
            } else if (std::fabs(T - 400.0) < eps) {
                return 19.39;
            } else if (std::fabs(T - 450.0) < eps) {
                return 20.10;
            } else if (std::fabs(T - 500.0) < eps) {
                return 20.82;
            } else if (std::fabs(T - 550.0) < eps) {
                return 21.54;
            } else if (std::fabs(T - 600.0) < eps) {
                return 22.25;
            } else if (std::fabs(T - 650.0) < eps) {
                return 22.97;
            } else if (std::fabs(T - 700.0) < eps) {
                return 23.69;
            } else if (std::fabs(T - 800.0) < eps) {
                return 25.12;
            } else if (true) {
                const double temps[] = {
                    20.0, 50.0, 100.0, 150.0, 200.0, 250.0, 300.0, 350.0,
                    400.0, 450.0, 500.0, 550.0, 600.0, 650.0, 700.0, 800.0
                };
                const double ks[] = {
                    13.94, 14.37, 15.08, 15.80, 16.52, 17.24, 17.95, 18.67,
                    19.39, 20.10, 20.82, 21.54, 22.25, 22.97, 23.69, 25.12
                };
                constexpr int n = sizeof(temps) / sizeof(temps[0]);

                if (T <= temps[0]) {
                    return ks[0];
                }
                if (T >= temps[n - 1]) {
                    return ks[n - 1];
                }

                for (int i = 0; i + 1 < n; ++i) {
                    if (T > temps[i] && T < temps[i + 1]) {
                        return ks[i] + (ks[i + 1] - ks[i]) * (T - temps[i]) / (temps[i + 1] - temps[i]);
                    }
                }
            }
        }





}
#include "CMflash.h"
#include <exception>
#include <iostream>

int main(int argc, char** argv){
  try{
    CMflashParameters parameters;
    parameters.SetParameters(argc, argv);
    CMflash app(parameters);
    app.Run();
  }catch(const std::exception& error){
    std::cerr << "Error: " << error.what() << '\n';
    return 1;
  }
  return 0;
}

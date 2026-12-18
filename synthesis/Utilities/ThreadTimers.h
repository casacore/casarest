//-*-C++-*-
#include <time.h>
#include <string>
#include <sys/syscall.h>
#include <sys/time.h>
#include <sys/resource.h>
#include <msvis/MSVis/UtilJ.h>

#ifndef SYNTHESIS_THREADTIMERS_H
#define SYNTHESIS_THREADTIMERS_H
namespace casacore {
  
  class Timers
  {
  public:
    Timers () { * this = getTime();}
    double cpu () const { return cpu_p;}
    double elapsed () const { return elapsed_p;}
    
    static Timers
    getTime (){
      
      struct timeval tVal;
      gettimeofday (& tVal, NULL);
      
      double elapsed = tVal.tv_sec + tVal.tv_usec * 1e-6;
      
      //Double cpu = ((Double) clock ()) / CLOCKS_PER_SEC; // should be in seconds
      
      struct rusage usage;
      
      int failed = getrusage (RUSAGE_THREAD, & usage);
      //      assert (! failed);
      
      double cpu = toSeconds (usage.ru_utime) + toSeconds (usage.ru_stime);
      
      return Timers (elapsed, cpu);
    }
    
    static double
    toSeconds (const struct timeval & t)
    {
      return t.tv_sec + t.tv_usec * 1e-6;
    }
    
  protected:
    
    double cpu_p;
    double elapsed_p;
    
    Timers (double elapsed, double cpu) : cpu_p (cpu), elapsed_p (elapsed) {}
  };
  
  class DT : private Timers
  {
    friend DT operator- (const Timers & tLater, const Timers & tEarlier);
  public:
    
    DT () : Timers (0, 0), n_p (0) {}
    
    DT &
    operator += (const DT & other)
    {
      cpu_p += other.cpu();
      elapsed_p += other.elapsed();
      n_p += 1;
      
      return * this;
    }
    
    double cpu () const { return Timers::cpu();}
    double elapsed () const { return Timers::elapsed();}
    int n() const { return n_p;}
    
    std::string
    formatAverage (const std::string & floatFormat = "%6.1f",
                   double scale=1000.0,
                   const std::string & units = "ms")  // to convert to ms
      const
    {
      std::string realFormat = casacore::utilj::format ("(el=%s,cp=%s,%%4.1f%%%%) %s",
					       floatFormat.c_str(), floatFormat.c_str(), units.c_str());
      int n = n_p != 0 ? n_p : 1;
      double c = cpu_p / n * scale;
      double e = elapsed_p / n * scale;
      double p = c / e * 100;
      
      std::string result = casacore::utilj::format (realFormat.c_str(), e, c, p);
      
      return result;
    }
    
  protected:
    
    DT (double elapsed, double cpu, int n) : Timers (elapsed, cpu), n_p (0) {}
    
  private:
    
    int n_p;
  };
  
  DT operator- (const Timers & tLater, const Timers & tEarlier);
}

#endif

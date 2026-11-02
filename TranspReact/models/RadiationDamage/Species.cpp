#include<Species.H>

namespace tr_species
{
    amrex::Vector<std::string> specnames(NUM_SPECIES);

    void init()
    {
        specnames[CV_ID]="vacancies";
        for(int i=FIRST_I_SPECIES;i<=NUM_I_SPECIES;i++)
        {
            specnames[i]=amrex::Concatenate("c",i,3);
        }
    }    
    void close()
    {
        specnames.clear();
    }
    int find_id(std::string specname)
    {
        int loc=-1;
        auto it=std::find(specnames.begin(),specnames.end(),specname);
        if(it != specnames.end())
        {
            loc=it-specnames.begin();
        }
        return(loc);
    }
}

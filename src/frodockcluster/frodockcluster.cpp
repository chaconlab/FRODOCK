#include <stdio.h>
#include <cli/CmdLine.h>
#include <libfrodockcluster/include/frodockcluster.h>

#define SWAP(a,b) temp=(a);(a)=(b);(b)=temp;
#define NAMESIZE 300

using namespace TCLAP;
using namespace std;

char in_input[NAMESIZE],in_pdb[NAMESIZE],in_output[NAMESIZE],in_output2[NAMESIZE];
float in_limit,in_limit2;
bool in_eval, is_sort, in_old;
int num_elem;
int in_num,in_numc;
void parseOptions(int argc, char** argv);
int rampi;
float rampd;


// Stops with a message: input that cannot be read or output that cannot be written.
static void fail(const char *what, const char *file)
{
	fprintf(stderr,"  Error->%s: %s\n",what,file);
	exit(1);
}

// Write one clusters file: the cluster count, the ligand centre when the old
// format is in use, then num_clusters records of num_elem floats taken from
// records. Stops through fail() if the file cannot be opened, as both of the
// blocks this replaces did. main() wrote two of these files, the plain one and
// the --stat one, and only the record array differs between them.
static void write_clusters(const char *filename, float *records, int num_clusters,
		int num_elem, bool in_old, float *center)
{
	FILE *f=fopen(filename,"wb");
	if(f==NULL)
		fail("Cannot write clusters file",filename);
	fwrite(&num_clusters,sizeof(int),1,f);
	if (in_old) fwrite(&center[0],  sizeof(float),  3, f);
	for (int i=0; i<num_clusters; i++)
	{
		fwrite(&(records[i*num_elem]),sizeof(float),num_elem,f);
	}
	fclose(f);
}

int main(int argc, char *argv[])
{

	int npeaksTotal = 0,num_clusters;
	float *buffer,*output_buffer, *output_buffer2;
	float center[3];
	bool output2=false;
	parseOptions(argc, argv);
	FILE *f=fopen(in_input,"rb");
	if(f==NULL)
		fail("Cannot open solutions file",in_input);
	if(fread(&npeaksTotal,  sizeof(int),  1, f)!=1 || npeaksTotal<0)
		fail("Truncated or invalid solutions file",in_input);
    fprintf(stderr,"Number of peaks %d\n", npeaksTotal);

    if (in_numc==-1)   {
    in_numc= npeaksTotal;
    fprintf(stderr,"Max number of clusters %d\n", in_numc);
    } else
    fprintf(stderr,"Number of clusters %d\n", in_numc);
    fprintf(stderr,"Cluster distance  %f\n", in_limit);

    if ((rampi!=10000000)&&(rampi > in_numc)) {
	fprintf(stderr," Exit ramps %d must be smaller than the number of clusters %d (--nc)\n", rampi, in_numc);
	exit(1);
    }

	if (in_old) {
		if(fread(&center[0],  sizeof(float),  3, f)!=3)
			fail("Truncated solutions file (ligand center)",in_input);
	    fprintf(stderr,"Center Lig %f %f %f\n", center[0],center[1],center[2]);
		}

	buffer=(float*)malloc(sizeof(float)*num_elem*npeaksTotal);
	if(fread(buffer,sizeof(float),num_elem*npeaksTotal,f)!=(size_t)(num_elem*npeaksTotal))
		fail("Truncated solutions file",in_input);
	fclose(f);

	if(strcmp(in_output2,"")!=0)
	{
		output2=true;
	}


	// Every value below comes from the command line, so none of the
	// ClusterOptions defaults is relied on here.
	ClusterOptions options(in_pdb, rampi, rampd);
	options.in_num=in_num;
	options.in_numc=in_numc;
	options.in_limit=in_limit;
	options.in_limit2=in_limit2;
	options.output2=output2;
	options.num_elem=num_elem;
	options.is_sort=is_sort;
	options.in_eval=in_eval;

	num_clusters=calcule_cluster(buffer, npeaksTotal,
			&output_buffer, &output_buffer2, options);

       fprintf(stderr,"Save %d clusters in %s\n", num_clusters, in_output);
	write_clusters(in_output, output_buffer, num_clusters, num_elem, in_old, center);

	if(output2)
		write_clusters(in_output2, output_buffer2, num_clusters, num_elem, in_old, center);

	free(buffer);
	free(output_buffer);
	if(output2)
		free(output_buffer2); // only allocated for the second output
	return 0;
}


void parseOptions(int argc, char** argv)
{
	string temp;
	chacon::CmdLine cmd("frodockcluster", "FRODOCK: clustering of docking solutions", "2.1" );

	try {
		//
		// Define required arguments no labeled
		//
		UnlabeledValueArg<string> input("data","Frodock solutions data filename.", true, "default","data");
		cmd.add( input );

		UnlabeledValueArg<string> pdb("pdb","Ligand pdb filename.", true, "default","pdb");
		cmd.add( pdb );

		SwitchArg old( "", "old", "Old format", false );
		cmd.add( old );

		ValueArg < float > Rampf( "","rampf", "Final cluster ramp distance interval ", false,1.0, "float" );
		cmd.add( Rampf );

		ValueArg < int > Ramps( "","ramps", "Steps for ramp clustering, chuncks [d-rampf]/ramps", false,1.0, "float" );
		cmd.add( Ramps );


		ValueArg < float > limit2( "c","distance_correlation", "Ratio of maximal correlation used to define correlation interval in clusters (default: 1.0).", false,1.0, "float" );
		cmd.add( limit2 );



		SwitchArg sort( "s", "sorted", "The solutions in input file are sorted by correlation (Skip sort operation).", false );
		cmd.add( sort );

		SwitchArg eval( "e", "evaluated", "input solution file is a evaluated Frodock file.", false );
		cmd.add( eval );

		ValueArg < int > num( "", "ns", "Maximum number of solutions to employ (default: unlimited).", false, -1, "int" );
		cmd.add( num );

		ValueArg < int > numc( "", "nc", "Maximum number of clusters to generate (default: unlimited).", false, -1, "int" );
		cmd.add( numc );

		ValueArg < float > limit( "d","distance_rmsd", "RMSD distance between clusters (default: 5.0).", false,5.0, "float" );
		cmd.add( limit );

		ValueArg < string > output( "o", "output", "Clustered solution output Frodock filename (default: frodockcluster.dat).", false, "frodockcluster.dat", "string" );
		cmd.add( output );

		ValueArg < string > output2( "", "stat", "Calculation of # solutions per cluster and store in a filename (default: none).", false, "", "string" );
		cmd.add( output2 );

		// Parse the command line.
		cmd.parse(argc,argv);

		is_sort=sort.getValue();

		in_eval=eval.getValue();

		if(in_eval)
			num_elem=11;
		else
		{
			num_elem=7;
		}
		strcpy(in_input,((temp=input.getValue()).c_str()));
		strcpy(in_output,((temp=output.getValue()).c_str()));
		strcpy(in_output2,((temp=output2.getValue()).c_str()));

		in_num=num.getValue();
		in_numc=numc.getValue();
		strcpy(in_pdb,((temp=pdb.getValue()).c_str()));
		in_limit=limit.getValue();
		in_limit2=limit2.getValue();

		if(Ramps.isSet()) {
			rampi=Ramps.getValue();

		       if (rampi < 1) {
		          fprintf(stderr," warning ramps %d > 1 \n", rampi);
		          rampi=1;
		       }
		}
		else rampi=10000000;

		if(Rampf.isSet()) {
		   rampd=Rampf.getValue();
		   if (rampd < in_limit ) {
		          fprintf(stderr," Exit rampf %f must be greater than %f (-d)\n", rampd, in_limit);
		          exit(1);
		    }

		   }
		else rampd=in_limit;


		if(old.isSet()) in_old=false;
		        else in_old=true;


	} catch ( ArgException& e )
	{
		cout << "  Error->" << e.error() << " " << e.argId() << endl;
		exit(1);
	}

}

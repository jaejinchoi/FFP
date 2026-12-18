#include <iostream>
using namespace std;

#include <cstdlib>

#include <string>
using std::string;

#include <cstring>
//to use memset

#include <sstream>

#include <getopt.h>

#include <fstream>

#include <cmath>

#include <vector>
using std::vector;

#include <future> //retrieve return value from thread(template), require environment option check, -std=c++11 -lpthread
using std::future;
using std::future_status;
//using std::future_errc;
//using std::future_error;
#include <chrono>
//using std::chrono::milliseconds;

#include <algorithm>
using std::sort;

#include <bitset>


#include <zlib.h>
#include <stdexcept>

///Found zlib function here http://mail-archives.apache.org/mod_mbox/trafficserver-dev/201110.mbox/%3CCACJPjhYf=+br1W39vyazP=ix
///eQZ-4Gh9-U6TtiEdReG3S4ZZng@mail.gmail.com%3E
#define MOD_GZIP_ZLIB_WINDOWSIZE 15
#define MOD_GZIP_ZLIB_CFACTOR    9
#define MOD_GZIP_ZLIB_BSIZE      8096

std::string decompress_deflate(const std::string& str, int &zs_ret)
{
    z_stream zs;                        // z_stream is zlib's control structure
    memset(&zs, 0, sizeof(zs));

    if (inflateInit(&zs) != Z_OK)
        throw(std::runtime_error("inflateInit failed while decompressing."));

    zs.next_in = (Bytef*)str.data();
    zs.avail_in = str.size();

    //int ret;
    char outbuffer[32768];
    std::string outstring;

    // get the decompressed bytes blockwise using repeated calls to inflate
    do {
        zs.next_out = reinterpret_cast<Bytef*>(outbuffer);
        zs.avail_out = sizeof(outbuffer);

        zs_ret = inflate(&zs, 0);

        if (outstring.size() < zs.total_out) {
            outstring.append(outbuffer, zs.total_out - outstring.size());
        }

    } while (zs_ret == Z_OK);

    inflateEnd(&zs);

    if (zs_ret != Z_STREAM_END) {          // an error occurred that was not EOF
        std::ostringstream oss;
        oss << "Exception during zlib decompression: (" << zs_ret << ") "
            << zs.msg;
        throw(std::runtime_error(oss.str()));
        exit(0); //exit when error occur during decompression

    }

    return outstring;
}



void read_binary_block(
    stringstream &t_stream
    , unsigned long &bytes_per_feature
    , unsigned long &bytes_per_value
    , int &feature_length
    , string &n_key
    , double &n_value
    , unsigned long &vocab_size
    )
{
	char t_chars[64];

    if (bytes_per_feature==0 && bytes_per_value==0) ///read header information
	{
        // determine vocab size can be done using file size (in bytes)
        // in bytes. (file_size - (header: sizeof(bytes_per_feature) + sizeof(bytes_per_value) + sizeof(feature_length)) ) / (bytes_per_feature + bytes_per_value)
        t_stream.seekg(0, ios::end);
        vocab_size = (unsigned long)(t_stream.tellg()) - sizeof(bytes_per_feature) - sizeof(bytes_per_value) - sizeof(feature_length);
        t_stream.seekg(0, ios::beg);


		t_stream.read(t_chars, sizeof(bytes_per_feature));
		bytes_per_feature = *reinterpret_cast<const unsigned long*>(t_chars);
		memset(&(t_chars[0]), 0, sizeof(t_chars)); //is this necessary?

		t_stream.read(t_chars, sizeof(bytes_per_value));
		bytes_per_value = *reinterpret_cast<const unsigned long*>(t_chars); //( t_stream.get(sizeof(bytes_per_value)).data() ); //expand 127 limit to 255 limit (4 letters -> 800, 20 letters -> 320)
		memset(&(t_chars[0]), 0, sizeof(t_chars));

		t_stream.read(t_chars, sizeof(feature_length));
		feature_length = *reinterpret_cast<const int*>(t_chars); //( t_stream.get(sizeof(feature_length)).data() ); //expand 127 limit to 255 limit (4 letters -> 800, 20 letters -> 320)
		memset(&(t_chars[0]), 0, sizeof(t_chars));

		n_key.resize(bytes_per_feature);
        
        // calculate vocab_size
        vocab_size = vocab_size / (bytes_per_feature + bytes_per_value);

	}

    t_stream.read(reinterpret_cast<char*>(&n_key[0]), bytes_per_feature); ///read feature
    t_stream.read(reinterpret_cast<char*>(&n_value), bytes_per_value);

}


void JSD_divergence( //jsdiv
    string &p_key
    , string &q_key
    , double &p_value
    , double &q_value
    , double &Hp
    , double &Hq
    , double &Hm
    )
{

    if ((p_key > q_key && q_value!=0) || p_value==0) ///add q_value
    {
        Hq-=q_value * log2(q_value);
        Hm-=q_value * log2(0.5 * q_value); ///p_value==0

        q_value=0;

    } else if ((p_key < q_key && p_value!=0) || q_value==0) ///add p_value
    {
        Hp-=p_value * log2(p_value);
        Hm-=p_value * log2(0.5 * p_value); ///q_value==0

        p_value=0;

    } else if (p_key==q_key && p_value!=0 && q_value!=0) ///p_key==q_key neither values are 0
    {
        Hm-=(p_value + q_value) * log2(0.5 * (p_value + q_value));
        Hp-=p_value * log2(p_value);
        Hq-=q_value * log2(q_value);

        p_value=0;
        q_value=0;

    }

}


void JSD_divergence_size_adjustment( //jsda
    string &p_key
    , string &q_key
    , double &p_value
    , double &q_value
    , double &Hp
    , double &Hq
    , double &Hm
    //, double &Hm_p
    //, double &Hm_q
    , double &p_vratio
    , double &q_vratio
    )
{

    if ((p_key > q_key && q_value!=0) || p_value==0) ///add q_value
    {
        Hq-=q_value * log2(q_value); //apply weight once at the last step to reduce computation
        Hm-=q_vratio * q_value * log2(q_vratio * q_value);

        q_value=0;
        
        //q_cnt+=1.0;

    } else if ((p_key < q_key && p_value!=0) || q_value==0) ///add p_value
    {
        Hp-=p_value * log2(p_value); //apply weight once at the last step to reduce computation
        Hm-=p_vratio * p_value * log2(p_vratio * p_value);

        p_value=0;
        
        //p_cnt+=1.0;

    } else if (p_key==q_key && p_value!=0 && q_value!=0) ///p_key==q_key neither values are 0
    {
        Hm-=( (p_vratio * p_value) + (q_vratio * q_value) ) * log2( (p_vratio * p_value) + (q_vratio * q_value) );
        Hp-=p_value * log2(p_value); //apply weight once at the last step to reduce computation
        Hq-=q_value * log2(q_value); //apply weight once at the last step to reduce computation

        p_value=0;
        q_value=0;
        
        //p_cnt+=1.0;
        //q_cnt+=1.0;
    }

}


///Kullback-Leibler distance. symmetrized relative entropy: ( KL(A||B) + KL(B||A) ) / 2
// by definition KL cannot handle if P(i) or Q(i) is 0 inside log, for instance, log2(P(i)) or log2(Q(i))
void KL_distance( //kls
    string &p_key
    , string &q_key
    , double &p_value
    , double &q_value
    , double &Hp
    , double &Hq
    , double &Hm
    )
{

    //cout << std::numeric_limits<double>::min() << endl; //hte smallest double number defined
    //to use KL, set 0 probability to the smallest double number (laplace's pseudo number)
    ///*
    if ((p_key > q_key && q_value!=0) || p_value==0) ///add q_value, p_value
    {
        Hq-=q_value * log2(q_value);

        Hp-=std::numeric_limits<double>::min() * log2(q_value);
        Hm-=q_value * log2(std::numeric_limits<double>::min()) + std::numeric_limits<double>::min()*log2(q_value);

        q_value=0;

    } else if ((p_key < q_key && p_value!=0) || q_value==0) ///add p_value
    {
        Hp-=p_value * log2(p_value);

        Hq-=std::numeric_limits<double>::min() * log2(p_value);
        Hm-=p_value * log2(std::numeric_limits<double>::min()) + std::numeric_limits<double>::min()*log2(p_value);

        p_value=0;

    } else if (p_key==q_key) // && p_value!=0 && q_value!=0) ///p_key==q_key neither values are 0
    {
        Hp-=p_value * log2(p_value);
        Hq-=q_value * log2(q_value);
        Hm-=(p_value * log2(q_value) + q_value * log2(p_value));

        p_value=0;
        q_value=0;

    }
    //*/

}


///Jaccard distance: 1 - ( n(intersection set) / n(union set) )
void JACCARD_distance( //jacc
    string &p_key
    , string &q_key
    , double &p_value
    , double &q_value
    , double &Hp
    , double &Hq
    , double &Hm
    )
{

    if ((p_key > q_key && q_value!=0) || p_value==0) ///only in set(q)
    {
        Hq+=1.0;

        q_value=0;

    } else if ((p_key < q_key && p_value!=0) || q_value==0) ///only in set(p)
    {
        Hp+=1.0;

        p_value=0;

    } else if (p_key==q_key && p_value!=0 && q_value!=0) ///set(p) and set(q) share
    {
        Hm+=1.0;

        p_value=0;
        q_value=0;

    }

}


//cos similarity is not metric (only directionality matters)
void Cosine_similarity( //cosd
    string &p_key
    , string &q_key
    , double &p_value
    , double &q_value
    , double &Hp
    , double &Hq
    , double &Hm
    )
{

    if ((p_key > q_key && q_value!=0) || p_value==0) ///add q_value
    {
        Hq+=pow(q_value, 2);
        //Hm-=(q_value*0)

        q_value=0;

    } else if ((p_key < q_key && p_value!=0) || q_value==0) ///add p_value
    {
        Hp+=pow(p_value, 2);
        //Hm-=(p_value*0)

        p_value=0;

    } else if (p_key==q_key && p_value!=0 && q_value!=0) ///p_key==q_key neither values are 0
    {
        Hm+=(p_value * q_value);
        Hq+=pow(q_value, 2);
        Hp+=pow(p_value, 2);

        p_value=0;
        q_value=0;

    }

}




//cos similarity is not metric (only directionality matters)
void Hellinger_distance(
    string &p_key
    , string &q_key
    , double &p_value
    , double &q_value
    , double &Hp
    , double &Hq
    , double &Hm
    )
{

    if ((p_key > q_key && q_value!=0) || p_value==0) ///add q_value
    {
        Hq+=q_value;
        q_value=0;

    } else if ((p_key < q_key && p_value!=0) || q_value==0) ///add p_value
    {
        Hp+=p_value;
        p_value=0;

    } else if (p_key==q_key && p_value!=0 && q_value!=0) ///p_key==q_key neither values are 0
    {
        Hm+=pow(sqrt(p_value) * sqrt(q_value), 2);
        p_value=0;
        q_value=0;

    }

}


double calculate_distance(string p_path, string q_f_buf
    , int delimiter_int
    , string distance_type
    )
{
    ///p -> istringstream, q -> cref, istringstream
    double p_value=0.0;
    double q_value=0.0;

    string p_key="";
    string q_key="";

    double Hm=0.0;
    //size adjustment variatns
    double Hm_p=0.0;
    double Hm_q=0.0;

    double Hp=0.0;
    double Hq=0.0;
    double r_value=0.0; //return distance value

    int p_zs_ret=0;
    unsigned long p_bytes_per_feature=0;
    unsigned long p_bytes_per_value=0;
	int p_feature_length=0;
    // double p_cnt=0.0; //p(x) vocabulary size
    unsigned long p_vocab_size = 0;

	//int q_zs_ret=0;
    unsigned long q_bytes_per_feature=0;
    unsigned long q_bytes_per_value=0;
	int q_feature_length=0;
    // double q_cnt=0.0; //q(x) vocabulary size
    unsigned long q_vocab_size = 0;

    ///set read_p_f
    ifstream read_f;
    string p_f_buf;

    read_f.open(p_path.c_str(), ios::in|ios::binary);
    read_f.seekg(0, ios::end);
    p_f_buf.resize(read_f.tellg()); //reach max size.
    read_f.seekg(0, ios::beg);
    read_f.read(&p_f_buf[0], p_f_buf.size());
    read_f.close();

    stringstream read_p_f(decompress_deflate(p_f_buf, p_zs_ret), ios::in|ios::out|ios::binary);
    read_p_f.seekg(0, ios::beg);
    p_f_buf.clear(); // possible?


    ///set read_q_f
    stringstream read_q_f(q_f_buf, ios::in|ios::out|ios::binary);
    read_q_f.seekg(0, ios::beg);

    ///read header info and check feature length
    read_binary_block(read_p_f, p_bytes_per_feature, p_bytes_per_value, p_feature_length, p_key, p_value, p_vocab_size);
    read_binary_block(read_q_f, q_bytes_per_feature, q_bytes_per_value, q_feature_length, q_key, q_value, q_vocab_size);

    // should be converted to double before division
    double p_vratio = double(p_vocab_size) / double(p_vocab_size + q_vocab_size);
    double q_vratio = double(q_vocab_size) / double(p_vocab_size + q_vocab_size);

    ///anything wrong during inflation/decompression step, or comparing with different feature lengths, should output an error value (-1)
    if (p_feature_length!=q_feature_length) //fool proof
    {
        cerr << "Different feature_lengths compared: " << p_feature_length << " vs. " << q_feature_length << endl;

        read_p_f.str(string());
        read_p_f.clear(); //clear flag
        p_f_buf.clear();

        read_q_f.str(string());
        read_q_f.clear(); //clear flag

        //r_value=-1.0;
        exit(0);

    }

    while (!read_p_f.eof() || !read_q_f.eof()) ///run until both files reach EOF()
    {
        if (p_value==0 && !read_p_f.eof())
        {
            read_binary_block(read_p_f, p_bytes_per_feature, p_bytes_per_value, p_feature_length, p_key, p_value, p_vocab_size);

        }

        if (q_value==0 && !read_q_f.eof())
        {
            read_binary_block(read_q_f, q_bytes_per_feature, q_bytes_per_value, q_feature_length, q_key, q_value, q_vocab_size);

        }

        if (p_value!=0 || q_value!=0) //requires to avoid nan
        {
            ///support various distances (or dissimilarity); can add more in future
            if (distance_type=="jsdiv" || distance_type=="jsdist") //JS-divergence
            {
                JSD_divergence(p_key, q_key, p_value, q_value, Hp, Hq, Hm);

            } else if (distance_type=="jacc") //JS-distance
            {
                JACCARD_distance(p_key, q_key, p_value, q_value, Hp, Hq, Hm);

            } else if (distance_type=="jsda") //JS-distance
            {
                JSD_divergence_size_adjustment(p_key, q_key, p_value, q_value, Hp, Hq, Hm, p_vratio, q_vratio);

            } else if (distance_type=="kls") //KL relative entropy symmetrized
            {
                KL_distance(p_key, q_key, p_value, q_value, Hp, Hq, Hm);

            } else if (distance_type=="cosd")
            {
                Cosine_similarity(p_key, q_key, p_value, q_value, Hp, Hq, Hm);

            } else if (distance_type=="held")
            {
                Hellinger_distance(p_key, q_key, p_value, q_value, Hp, Hq, Hm);
            }


        }
    }

    ///clear variables and containers
    read_p_f.str(string());
    read_p_f.clear(); //clear flag
    p_f_buf.clear();

    read_q_f.str(string());
    read_q_f.clear(); //clear flag
    ///q_f_buf is a constant reference


	if (r_value==-1)
	{
    	return r_value;
	}


    if (distance_type=="jsdiv")
    {
        r_value = 0.5*(Hm - Hp - Hq); //[0,1] bound

    } else if (distance_type=="jsdist") //JS-divergence
    {
        r_value = sqrt(0.5*(Hm - Hp - Hq)); //[0,1] bound

    } else if (distance_type=="jacc") //JS-distance
    {
        r_value = (Hp + Hq) / (Hp + Hq + Hm);

    } else if (distance_type=="jsda") //size-weighted JS-distance
    {
        r_value = Hm - (p_vratio*Hp) - (q_vratio*Hq);

    } else if (distance_type=="kls") //KL relative entropy symmetrized
    {
        r_value = 0.5*(Hm - Hp - Hq); //[0, x) lower bounded

    } else if (distance_type=="cosd") //cosine dissimilarity; non-metric
    {
        r_value = 1 - (Hm / (sqrt(Hp)*sqrt(Hq))); //[0,1] bound, nom-negative; convert cosine similarity to dissimilarity

    } else if (distance_type=="held") //hellinger distance; metric
    {
        r_value = sqrt(Hp + Hq + Hm) / sqrt(2); //[0,1] bound, non-negative; Hellinger distance = sqrt( sum( (sqrt(p) - sqrt(q))^2 ) / sqrt(2))
        // omitting divide by sqrt(2) result in [0, sqrt(2)] bound, but still non-negative; sqrt(2) is about 1.414

    }


	return r_value;

}



struct future_handle
{
    int n_row;
    int n_col;
    future<double> n_fut;
    bool in_act=false;

};


void print_value_vector_str(
    stringstream &output_stream
    , vector< vector<double> > &fut_value_vector
    , vector<string> &load_path_vector
    , bool symmetric_flag
    , bool item_tab_flag
    , string &output_file_path
    )
{

    size_t stream_size_t=0;
    char* stream_buf=NULL;

    string base_name_str; //basename of path(file name)
    double n_value=0.0; //to store each value

    // a number of taxons at the first line of distance matrix (file)
    stream_size_t = snprintf(NULL, 0, "%d\n", (int)load_path_vector.size());
    stream_buf = (char*)realloc(stream_buf, (stream_size_t+1)*sizeof(char *));

    snprintf(stream_buf, size_t(stream_buf), "%d\n", (int)load_path_vector.size());
    output_stream << stream_buf; //item_size


    for (vector< vector<double> >::size_type r_it=0; r_it<load_path_vector.size(); r_it++)
    {
        base_name_str = load_path_vector[r_it].substr(load_path_vector[r_it].rfind('/')+1);

        ///9 characters maximum; for PHYLIP format
        if (item_tab_flag==false && base_name_str.length()>9) //and original item name is longer than 9 characters
        {
            base_name_str.erase(base_name_str.begin()+9, base_name_str.end()); //in c++, string variable end with 'string/' so require -1
        }

        stream_size_t = snprintf(NULL, 0, (item_tab_flag==false) ? "%-10s" : "%s\t", base_name_str.c_str()); ///item names, with a character limit 10(or 9)
        stream_buf = (char*)realloc(stream_buf, (stream_size_t+1)*sizeof(char *));
        snprintf(stream_buf, size_t(stream_buf), (item_tab_flag==false) ? "%-10s" : "%s\t", base_name_str.c_str());

        output_stream << stream_buf; //feed item name


        for (vector<double>::size_type c_it=0; c_it<fut_value_vector.size(); c_it++)
        {
            if (symmetric_flag==false && c_it>r_it) break; ///only print low triangular matrix, including self-distance

            //find and access low triangular matrix value to symmetrize, if required
            //self-distance is 0, thus, not actually calculated
            n_value = (r_it==c_it) ? 0.0 : fut_value_vector[ (r_it > c_it) ? r_it : c_it ][ (r_it > c_it) ? c_it : r_it ];

            ///print below 8 decimal places of (double) precision
            //true: no tab after self-distance, in lower triangular distance, false: tab after each value
            stream_size_t = snprintf(NULL, 0, "%.8g", n_value);
            stream_buf = (char*)realloc(stream_buf, (stream_size_t+1)*sizeof(char *));
            snprintf(stream_buf, size_t(stream_buf), "%.8g", n_value);

            output_stream << stream_buf; //feed values

            // add a tab after each value except the last value in each row
            if ((symmetric_flag==false && c_it<r_it) || (symmetric_flag==true && c_it<fut_value_vector.size()))
            {
                output_stream << "\t"; ///add delimiters between values
            }
                

        }
        output_stream << "\n"; ///always add line break after each row

        fut_value_vector[r_it].clear(); //empty vector
    }

    free(stream_buf);

    
    if (output_file_path!="")
    {
        ofstream output_f(output_file_path.c_str(), ios::out|ios::trunc); //trunc: overwrite existing file; out: write to file
        output_f << output_stream.rdbuf();
        output_f.close();

    } else
    {
        cout << output_stream.str(); ///output a matrix
    }

}


///calculate JS Divergence using multiple threads
void multi_thread_manage(
    vector< vector<double> > &fut_value_vector
    , vector<string> &load_path_vector
    , int thread_n_limit
    , int delimiter_int
    , int start_item_n
    , string distance_type
    )
{
    ///prepare multi-threading
    future_handle fut_struct[thread_n_limit];
    fut_value_vector.resize(load_path_vector.size());

    int n_row=0;
    int n_col=0;

    int rev_pos=0;
    bool input_occur=false;

    ///prepare a constant reference
    ifstream read_f;
    string q_f_buf;
    string q_decompress_buf;
    int q_zs_ret=0;


    for (vector< vector<double> >::size_type r_it=start_item_n; r_it<load_path_vector.size(); ++r_it)
    {
        fut_value_vector[r_it].resize(r_it);

        ///shared across threads
        if (r_it!=0)
        {
            ///efficient method to copy a whole file content to memory
            ///http://insanecoding.blogspot.com/2011/11/how-to-read-in-file-in-c.html
            read_f.open(load_path_vector[r_it].c_str(), ios::in|ios::binary);
            read_f.seekg(0, ios::end);
            q_f_buf.resize(read_f.tellg()); //reach max size.
            read_f.seekg(0, ios::beg);
            read_f.read(&q_f_buf[0], q_f_buf.size());
            read_f.close();

        }

        ///independent per thread
        for (int cy1=0; cy1!=thread_n_limit; ++cy1)
        {
            if (fut_struct[cy1].in_act==true)
            {
                n_row=fut_struct[cy1].n_row;
                n_col=fut_struct[cy1].n_col;
                fut_value_vector[n_row][n_col]=fut_struct[cy1].n_fut.get();

                fut_struct[cy1].in_act=false;

            }

        }

        if (!q_f_buf.empty()) ///clear a constant reference
        {
            q_decompress_buf = decompress_deflate(q_f_buf, q_zs_ret);

            if (q_zs_ret!=Z_STREAM_END) //q_file decompress sanity check
            {
                cerr << "Z_STREAM | decompression unsuccessful: " << load_path_vector[r_it] << endl;
                exit(0);
            }

            q_f_buf.clear();

        }


        for (vector<vector<double>>::size_type c_it=0; c_it<r_it; ++c_it)
        {
            input_occur=false;

            while (input_occur==false)
            {
                if (rev_pos>=thread_n_limit)
                {
                    rev_pos=0;
                }

                for (int cy1=rev_pos; cy1!=thread_n_limit; ++cy1)
                {
                    ///check running-finished task
                    if (fut_struct[cy1].in_act==true && fut_struct[cy1].n_fut.wait_for(std::chrono::milliseconds(0))==future_status::ready)
                    {
                        n_row=fut_struct[cy1].n_row;
                        n_col=fut_struct[cy1].n_col;

                        fut_value_vector[n_row][n_col]=fut_struct[cy1].n_fut.get(); //now future status vecome valid()

                        fut_struct[cy1].in_act=false;

                    }

                    ///input new task
                    if (fut_struct[cy1].in_act==false)
                    {
                        fut_struct[cy1].n_row=r_it;
                        fut_struct[cy1].n_col=c_it;

                        ///input is [feature][feature value] format
                        fut_struct[cy1].n_fut=async(
                            launch::async
                            , calculate_distance
                            , load_path_vector[c_it]
                            , std::cref(q_decompress_buf)
                            , delimiter_int
                            , distance_type
                        );

                        fut_struct[cy1].in_act=true;
                        input_occur=true;

                        rev_pos++; ///reserve next thread number

                        break;

                    }

                }

            }

        }

		///final check to finsih remaining running thread
		for (int cy1=0; cy1!=thread_n_limit; ++cy1)
		{
			if (fut_struct[cy1].in_act==true)
			{
				n_row=fut_struct[cy1].n_row;
				n_col=fut_struct[cy1].n_col;
				fut_value_vector[n_row][n_col]=fut_struct[cy1].n_fut.get();

				fut_struct[cy1].in_act=false;
			}

		}

    }

    q_decompress_buf.clear();
    //print_value_vector(fut_value_vector, load_path_vector);

}


int read_reserved_matrix(
    vector< vector<double> > &fut_value_vector //fill in distance matrix values and update load_path_vector (ordered index)
    , vector<string> &load_path_vector
    , string &reserve_matrix_path
    , bool item_tab_flag
    )
{
    ifstream read_f;
    string read_line;

    string taxon_name;
    vector<string> taxon_name_vector; ///to store item names, which is equivalent to file_name
    
    string each_value_str;
    vector<double> row_value_vector; ///to store values in each row
    int item_count=0; ///a number of items in a reserved matrix, also count rows

    read_f.open(reserve_matrix_path.c_str(), ios::in);
    getline(read_f, read_line, '\n'); ///first line of matrix indicate the number of items #discard

    while (getline(read_f, read_line, '\n')) //iterate the remaining lines
    {
        stringstream line_stream(read_line, ios::out|ios::in|ios::ate); //define and feed each read_line

        if (read_line!="") //skip empty lines
        {
            line_stream >> taxon_name; //delimit by white spaces; skip leading white spaces (consecutive spaces or tabs)
            
            taxon_name_vector.push_back(taxon_name); //store item name in order

            //process values (the remaining items in each row other than taxon_name)
            // reform to triangular distance matrix
            for (int i = 0; i < item_count; i++) //
            {
                line_stream >> each_value_str;
                row_value_vector.push_back(stod(each_value_str)); //store each value as double
            }

            fut_value_vector.push_back(row_value_vector);
            row_value_vector.clear();

            item_count++; //cumulative; also count rows
        }

    }
    read_f.close();

    //rearrange load_path_vector based on the order taxon names in a reserved distance matrix
    string file_name;
    vector<string>::iterator corrs_name_pos; //iterator to find taxon name in taxon_name_vector
    int filepath_replace_cnt=0; //count how many items in taxon_name_vector are replaced to corresponding file paths

    for (vector<string>::iterator it=load_path_vector.begin(); it!=load_path_vector.end(); ++it)
    {
        //get filename(basename) equivalent
        //https://stackoverflow.com/questions/8520560/get-a-file-name-from-a-path
        file_name = (*it).substr((*it).find_last_of("/\\")+1);

        if (file_name.length()>9 && item_tab_flag==false) //trim when item_tab_flag is false and indicated to take only 9 characters
        {
            file_name.erase(file_name.begin()+9, file_name.end()); ///in c++, string variable end with 'string/' so require -1

        }

        corrs_name_pos = find(taxon_name_vector.begin(), taxon_name_vector.end(), file_name); //find a position where file (basename) matches to taxon_name_vector

        if (corrs_name_pos!=taxon_name_vector.end()) //exist
        {
            //replace taxon name to file path
            taxon_name_vector[int(distance(taxon_name_vector.begin(), corrs_name_pos))] = *it;
            filepath_replace_cnt++; //count successfully replaced taxon_name -> file paths

        } else //not exist in the reserved matrix, thus, add as a new
        {
            taxon_name_vector.push_back(*it);
        }

    }
    //

    if (filepath_replace_cnt!=item_count) //means not fully covering reserved matrix items
    {
        return(-1); //indicate failure

    } else{
        load_path_vector = taxon_name_vector; ///replace original load_path_vector to order reserved(including new) load_path_vector, named taxon_name_vector
        return(item_count);
    }

}


void show_help()
{
    cout << "Usage: [option] [load_paths] > [save_path (standard output)]\n";
    cout << "--help | -h, show help\n";
    cout << "--version | -v, show version information\n";
    cout << "--thread | -t [int], set number of threads (default = 5)\n";
    cout << "--reserved | -r [path], input reserved distance matrix\n";
    cout << "--symmetric | -s, output a symmetric matrix; default is a low triangular matrix\n";
    cout << "--out | -o [path], override standard output and write to a file; recommend to use absolute path\n";
    cout << "-T, Use TAB as a separator between row names and distances. Default is PHYLIP format that limit row names up to 9 characters\n";
    

    // various distances
    cout << "--distance | -d [str], type of distance or dissimilarity metric\n";
    cout << "\tjsdiv : Jensen-Shannon Divergence (JS divergence)\n";
    cout << "\tjsdist: Jensen-Shannon Distance (JS distance = square_root(JS divergence))\n";
    cout << "\tjacc : Jaccard Distance\n";
    cout << "\tcosd : Cosine Dissimilarity (1.0 - cosine similarity; cosine similarity = 1.0 means exactly same)\n";
    cout << "\theld : Hellinger Distance\n";

    // https://stats.stackexchange.com/questions/97938/calculate-the-kullback-leibler-divergence-in-practice
    cout << "\tkls : Symmetrized (Kullback-Leibler) relative entropy; [0, inf)\n";
    cout << "\t\tKL assumes (P(i) or Q(i) !=0 or 1) and cannot define 0 probability\n";
    cout << "\t\tThus, use Laplace's pseudonumber to improvise (std::numeric_limits<double>::min() !=0)\n";

    //experimental feature
    cout << "\t(Experimental distances)\n";
    cout << "\tjsda : Size-weighted Jensen-Shannon Divergence\n";
    cout << "\t\tWeighted by vocabulary size; Dist(P||Q) = a*KL(P||a*P + b*Q) + b*KL(P||a*P + b*Q); a+b = 1.0, a <> b, a and b are vocabulary size ratio\n";

}


void show_profile()
{
    cout << "JSD distance calculate; 2v.4.2\n";
    cout << "Value presentation: a point below 8 decimal places (%.8g)\n";
    cout << "Code by JaeJin Choi; https://github.com/jaejinchoi/FFP\n";
    // cout << "Compile; g++ -std=c++11 -pthread -o (output) (this script) -lz\n";
    cout << "Require; zlib 1.2.8+\n";

}


int main(int argc, char** argv)
{

    int opt;
    //int opt_index;
    int delimiter_int = 10; //char(10)=="\n"
    int thread_n_limit=5; ///default, 5 threads

    bool symmetric_flag=false; ///default, output a low triangular matrix
    bool js_distance_flag=false; ///default, output JS divergence
    string reserve_matrix_path="";

    bool item_tab_flag=false; //default is false, limit item name length by 9 characters, in PHYLIP format. true accept full item names and use tab as a separator

    string output_file_path=""; //default is empty, output to standard output; if not empty, write to a file

    ///check supported distance_type
    string distance_type="jsdiv"; //default is jsd : js-divergence. using string form
    vector<string> able_distance_type = {
        "jsdiv" //JS-divergence; non-metric
        , "jsdist" //JS-distance; metric
        , "jacc" //Jaccard; metric
        , "jsda" //JS-divergence weighted (experimental); non-metric
        , "kls" //KL relative entropy symmetrized
        , "cosd" // cosine dissimilarity; non-metric
        , "held" // Hellinger distance; metric
        };

    //using getopt_long (requires struct defining long form options)
    static struct option long_options[] = {
        {"thread", required_argument, NULL, 't'}, //NULL or nullptr?
        {"reserved", required_argument, NULL, 'r'}, //using long-form only
        {"distance", required_argument, NULL, 'd'},
        {"symmetric", no_argument, NULL, 's'},
        {"tab", no_argument, NULL, 'T'},
        {"help", no_argument, NULL, 'h'},
        {"version", no_argument, NULL, 'v'},
        {"out", required_argument, NULL, 'o'},
        {0, 0, 0, 0}
    };

    // while ((opt = getopt(argc, argv, "ht:r:d:vsT")) !=EOF) #simple argument take
    while ((opt = getopt_long(argc, argv, "ht:r:d:vsTo:", long_options, NULL)) !=EOF) // EOF = -1
    {
        switch (opt)
        {
            case 'h':
                show_help();
                exit(EXIT_SUCCESS);

            case 'v':
                show_profile();
                exit(EXIT_SUCCESS);

            case 't':
                thread_n_limit=max(1, atoi(optarg)); ///least 1 thread or not run
                break;

            ///*
            case 'r':
                reserve_matrix_path=string(optarg);
                break;
            //*/

            case 'd':
                distance_type = string(optarg);
                break;

            case 's':
                symmetric_flag=true;
                break;

            case 'T':
                item_tab_flag=true; //enable TAB as an item name separator; disable PHYLIP format
                break;

            case 'o':
                output_file_path = string(optarg); // Handle output file option
                break;
            //*
            case '?':
            default:
                //show_help();
                exit(0);

            //*/
        }
    }

    if (std::find(able_distance_type.begin(), able_distance_type.end(), distance_type)==able_distance_type.end()) //not in
    {
        cerr << "Unsupported distance type requested: " << distance_type << endl;
        exit(0);
    }


    vector<string> load_path_vector;
    vector< vector<double> > fut_value_vector;

    int start_item_n=0; ///a reserved_matrix parameter

    stringstream output_stream(ios::out|ios::in|ios::ate);
    output_stream.str(string());
    int input_load_path_cnt=0;

    if (argc - optind > 1)
    {
        while (argc!=optind)
        {
            load_path_vector.push_back(argv[optind]);
            optind++;
        }

        input_load_path_cnt=load_path_vector.size();
        sort(load_path_vector.begin(), load_path_vector.end());

        if (reserve_matrix_path!="")
        {
            start_item_n = read_reserved_matrix(fut_value_vector, load_path_vector, reserve_matrix_path, item_tab_flag);
            
            if (start_item_n == -1)
            {
                cerr << "Check if (taxon) items in the reserved matrix are all included in input files" << endl;
                exit(0);
            }
        }

        multi_thread_manage(
            fut_value_vector
            , load_path_vector
            , thread_n_limit
            , delimiter_int
            , start_item_n
            , distance_type
        ); ///multi-threading; calculate JS Divergence

        print_value_vector_str(
            output_stream
            , fut_value_vector
            , load_path_vector
            , symmetric_flag
            , item_tab_flag
            , output_file_path
        ); ///final output (standard output)

        output_stream.str(string()); //clear stream
        output_stream.clear(); //clear flag

    } else
    {
        cerr << "A number of input items should be least a pair" << endl;

    }

}


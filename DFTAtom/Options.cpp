#include "Options.h"
#include "GridDefaults.h"

#include <wx/stdpaths.h> 

Options::Options()
	: Z(36), MultigridLevels(DFT::GridDefaults::Levels), MaxR(DFT::GridDefaults::MaxR),
	deltaGrid(DFT::GridDefaults::Delta), alpha(0.5), method(0),
	m_fileconfig(nullptr)
{
}


void Options::Open()
{
	if (m_fileconfig) return;

	wxString dir = wxStandardPaths::Get().GetConfigDir() + wxFileName::GetPathSeparator();

	if(!wxFileName::DirExists(dir))
		wxFileName::Mkdir(dir, 0777, wxPATH_MKDIR_FULL);

	wxString iniFilePath = dir + "DFTAtom.ini";

	m_fileconfig = new wxFileConfig("DFTAtom", wxEmptyString, iniFilePath);

	wxConfigBase::Set(m_fileconfig);
}


void Options::Close()
{
	delete m_fileconfig;
	m_fileconfig = nullptr;
	wxConfigBase::Set(nullptr);
}

void Options::Load()
{
	Open();
	wxConfigBase *conf = wxConfigBase::Get(false);
	if (conf)
	{		
		Z = conf->ReadLong("/Z", 36);
		MultigridLevels = conf->ReadLong("/MultigridLevels", DFT::GridDefaults::Levels);

		MaxR = conf->ReadDouble("/MaxR", DFT::GridDefaults::MaxR);
		deltaGrid = conf->ReadDouble("/deltaGrid", DFT::GridDefaults::Delta);
		alpha = conf->ReadDouble("/alpha", 0.5);

		method = conf->ReadLong("/Method", 0);
	}
	Close();
}

void Options::Save()
{
	Open();
	wxConfigBase *conf=wxConfigBase::Get(false);
	if (conf)
	{		
		conf->Write("/Z", static_cast<long int>(Z));
		conf->Write("/MultigridLevels", static_cast<long int>(MultigridLevels));
		
		conf->Write("/MaxR", MaxR);
		conf->Write("/deltaGrid", deltaGrid);
		conf->Write("/alpha", alpha);

		conf->Write("/Method", method);
	}

	if (m_fileconfig)
		m_fileconfig->Flush();
	Close();
}

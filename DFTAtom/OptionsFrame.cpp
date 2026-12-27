#define wxNEEDS_DECL_BEFORE_TEMPLATE

#include <wx/statline.h>
#include <wx/valgen.h>
#include <wx/valnum.h>
#include <wx/panel.h>
#include <wx/bookctrl.h>

#include "DFTAtomApp.h"
#include "OptionsFrame.h"
#include "DFTAtomFrame.h"
#include "GridDefaults.h"

#define ID_Z 101
#define ID_MULTIGRID 102
#define ID_R 103
#define ID_DELTA 104
#define ID_ALPHA 105
#define ID_METHOD 106

wxDECLARE_APP(DFTAtomApp);


wxIMPLEMENT_CLASS(OptionsFrame, wxDialog);

wxBEGIN_EVENT_TABLE(OptionsFrame, wxDialog)
EVT_CLOSE(OptionsFrame::OnClose)
wxEND_EVENT_TABLE()

OptionsFrame::OptionsFrame(const Options& opt, const wxString & title, wxWindow* parent)
	: wxDialog(parent, wxID_ANY, title, wxDefaultPosition, wxSize(300, 255)) 
{
	options = opt;
	CreateControls();
	Layout();
	Centre();
}

bool OptionsFrame::TransferDataFromWindow()
{
	if (!wxDialog::TransferDataFromWindow()) return false;
	
	wxTextCtrl* MultilevelCtrl = (wxTextCtrl*)FindWindow(ID_MULTIGRID);
	wxString str = MultilevelCtrl->GetValue();
	long int val = 0;
	if (!str.ToLong(&val)) return false;
	if (val < 10 || val > 20)
	{
		wxMessageBox("Please enter between 10 and 20 levels", "Validation", wxOK | wxICON_INFORMATION, this);

		return false; 
	}

	return true;
}

void OptionsFrame::OnClose(wxCloseEvent& event)
{
	event.Skip();
}


void OptionsFrame::CreateControls()
{
	// box to contain them all
	wxBoxSizer *vbox = new wxBoxSizer(wxVERTICAL);
	SetSizer(vbox);	

	// box with margin to contain option controls
	wxBoxSizer* boxSizer = new wxBoxSizer(wxVERTICAL);
	vbox->Add(boxSizer, 0, wxGROW, 5);

	boxSizer->AddSpacer(5);

	// *****************************************************************
	// Controls

	wxBoxSizer* box = new wxBoxSizer(wxHORIZONTAL);
	boxSizer->Add(box, 0, wxGROW, 5);

	wxStaticText* label = new wxStaticText(this, wxID_STATIC, "&Z:", wxDefaultPosition, wxSize(60, -1), wxALIGN_RIGHT);
	box->Add(label, 0, wxALIGN_LEFT|wxALIGN_CENTER_VERTICAL, 5);
	
	wxString str = wxString::Format(wxT("%i"), options.Z);
	wxTextCtrl* ZCtrl = new wxTextCtrl(this, ID_Z, str, wxDefaultPosition, wxSize(60, -1), 0);
	box->Add(ZCtrl, 0, wxALIGN_CENTER_VERTICAL, 5);

	box->Add(5, 5, 1, wxALIGN_CENTER_VERTICAL, 5); // pushes to the right

	label = new wxStaticText(this, wxID_STATIC, "&Multigrid levels:", wxDefaultPosition, wxDefaultSize, wxALIGN_RIGHT);
	box->Add(label, 0, wxALIGN_LEFT|wxALIGN_CENTER_VERTICAL, 5);

	str = wxString::Format(wxT("%i"), options.MultigridLevels);
	wxTextCtrl* MultigridCtrl = new wxTextCtrl(this, ID_MULTIGRID, str, wxDefaultPosition, wxSize(60, -1), 0);
	box->Add(MultigridCtrl, 0, wxALIGN_CENTER_VERTICAL, 5);

	box->AddSpacer(5);

	boxSizer->AddSpacer(5);

	box = new wxBoxSizer(wxHORIZONTAL);
	boxSizer->Add(box, 0, wxGROW, 5);

	label = new wxStaticText(this, wxID_STATIC, "Max &R:", wxDefaultPosition, wxSize(60, -1), wxALIGN_RIGHT);
	box->Add(label, 0, wxALIGN_LEFT|wxALIGN_CENTER_VERTICAL, 5);

	str = wxString::Format(wxT("%f"), options.MaxR);
	wxTextCtrl* RCtrl = new wxTextCtrl(this, ID_R, str, wxDefaultPosition, wxSize(60, -1), 0);
	box->Add(RCtrl, 0, wxALIGN_CENTER_VERTICAL, 5);

	box->Add(5, 5, 1, wxALIGN_CENTER_VERTICAL, 5); // pushes to the right

	label = new wxStaticText(this, wxID_STATIC, "&Delta grid:", wxDefaultPosition, wxDefaultSize, wxALIGN_RIGHT);
	box->Add(label, 0, wxALIGN_LEFT|wxALIGN_CENTER_VERTICAL, 5);

	str = wxString::Format(wxT("%f"), options.deltaGrid);
	wxTextCtrl* DeltaCtrl = new wxTextCtrl(this, ID_DELTA, str, wxDefaultPosition, wxSize(60, -1), 0);
	box->Add(DeltaCtrl, 0, wxALIGN_CENTER_VERTICAL, 5);

	box->AddSpacer(5);

	boxSizer->AddSpacer(5);

	box = new wxBoxSizer(wxHORIZONTAL);
	boxSizer->Add(box, 0, wxGROW, 5);

	label = new wxStaticText(this, wxID_STATIC, "Mi&xing:", wxDefaultPosition, wxSize(60, -1), wxALIGN_RIGHT);
	box->Add(label, 0, wxALIGN_LEFT|wxALIGN_CENTER_VERTICAL, 5);

	str = wxString::Format(wxT("%f"), options.alpha);
	wxTextCtrl* AlphaCtrl = new wxTextCtrl(this, ID_ALPHA, str, wxDefaultPosition, wxSize(60, -1), 0);
	box->Add(AlphaCtrl, 0, wxALIGN_CENTER_VERTICAL, 5);


	box->AddSpacer(5);
	boxSizer->AddSpacer(5);

	box = new wxBoxSizer(wxHORIZONTAL);
	boxSizer->Add(box, 0, wxGROW, 5);

	box->AddSpacer(5);

	wxArrayString choices;
	choices.Add("LDA");
	choices.Add("LSDA");
	wxRadioBox* m_radioBox = new wxRadioBox(this, ID_METHOD, "Method", wxDefaultPosition, wxDefaultSize, choices, 2, wxRA_VERTICAL);
	box->Add(m_radioBox, 0, wxALIGN_CENTER_VERTICAL, 5);


	// *****************************************************************
	// Validators

	wxIntegerValidator<int> val1(&options.Z, wxNUM_VAL_DEFAULT);
	val1.SetRange(1, 118);
	ZCtrl->SetValidator(val1);

	wxIntegerValidator<int> val2(&options.MultigridLevels, wxNUM_VAL_DEFAULT);
	val2.SetRange(1, 20);
	MultigridCtrl->SetValidator(val2);

	wxFloatingPointValidator<double> dblVal1(&options.MaxR);
	dblVal1.SetRange(1, 90);
	dblVal1.SetPrecision(2);
	RCtrl->SetValidator(dblVal1);

	wxFloatingPointValidator<double> dblVal2(&options.deltaGrid);
	dblVal2.SetRange(0, 1);
	dblVal2.SetPrecision(8);
	DeltaCtrl->SetValidator(dblVal2);

	wxFloatingPointValidator<double> dblVal3(&options.alpha);
	dblVal3.SetRange(0, 0.99); // A weight of 1 freezes the old density.
	dblVal3.SetPrecision(2);
	AlphaCtrl->SetValidator(dblVal3);

	m_radioBox->SetValidator(wxGenericValidator(&options.method));

	// *****************************************************************
	
	boxSizer->AddSpacer(5);

	wxStaticLine* line = new wxStaticLine(this, wxID_STATIC, wxDefaultPosition, wxDefaultSize, wxLI_HORIZONTAL);
	boxSizer->Add(line, 0, wxGROW, 5);

	// Edit only the grid fields. The dialog saves changes on OK.
	wxBoxSizer *hbox = new wxBoxSizer(wxHORIZONTAL);
	auto* gridDefaults = new wxButton(this, wxID_ANY, "Grid defaults");
	gridDefaults->SetToolTip("Reset multigrid levels, maximum radius and delta grid");
	gridDefaults->Bind(wxEVT_BUTTON, [MultigridCtrl, RCtrl, DeltaCtrl](wxCommandEvent&) {
		MultigridCtrl->ChangeValue(wxString::Format("%d", DFT::GridDefaults::Levels));
		RCtrl->ChangeValue(wxString::Format("%g", DFT::GridDefaults::MaxR));
		DeltaCtrl->ChangeValue(wxString::Format("%g", DFT::GridDefaults::Delta));
	});
	
	wxButton *okButton = new wxButton(this, wxID_OK, "Ok", wxDefaultPosition, wxSize(70, 30));
	wxButton *closeButton = new wxButton(this, wxID_CANCEL, "Cancel", wxDefaultPosition, wxSize(70, 30));

	hbox->Add(gridDefaults, 0, wxALIGN_CENTER_VERTICAL);
	hbox->AddStretchSpacer();
	hbox->Add(okButton, 0);
	hbox->Add(closeButton, 0, wxLEFT, 5);

	vbox->Add(hbox, 0, wxEXPAND | wxALL, 8);
	vbox->SetSizeHints(this);
}
